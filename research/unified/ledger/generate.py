"""Construct synthetic raw records for an engineering design. All files are simulated."""
import csv, gzip, io, json
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

HERE=Path(__file__).resolve().parent
D=HERE/"data"
rng=np.random.default_rng(920147)
CFG=json.loads((HERE/"protocol.json").read_text())
M=np.array([.32,.20]); K=np.array([16.,10.]); B=np.array([.015,.010])
L=.10; G=12000.; MY=.012; J=.000160
gains={"X":(.0101,.020,4e-6),"W":(.0099,-.015,4e-6),"y":(.00204,.025,3e-6),
       "port_X":(.20,.015,.00020),"port_W":(.198,-.022,.00020),
       "static_X":(1.01,.004,.00035),"static_W":(.994,-.006,.00035)}

def save(name, names, rows, compressed=False):
    target=D/name
    with ExitStack() as stack:
        if compressed:
            raw=stack.enter_context(target.open("wb"))
            zipped=stack.enter_context(gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0))
            f=stack.enter_context(io.TextIOWrapper(zipped,newline=""))
        else:
            f=stack.enter_context(target.open("w",newline=""))
        writer=csv.writer(f);writer.writerow(names)
        for row in rows:
            writer.writerow([format(v,'.10g') if isinstance(v,(float,np.floating)) else v for v in row])

def sensor(name, value):
    g,z,sd=gains[name]
    return np.asarray(value)/g + z + rng.normal(0,sd/g,np.asarray(value).shape)

def calibrations():
    rows=[]
    for c,(gain,zero,sd) in gains.items():
        span={"X":.040,"W":.050,"y":.020,"static_X":5.,"static_W":5.,"port_X":.8,"port_W":.8}[c]
        for ref in np.linspace(-span,span,9):
            for _ in range(4):
                rows.append((c,ref,sensor(c,ref).item(),sd,.0005*span))
    save("calibration.csv",["channel","reference_SI","reading_V","sensor_std_SI","reference_std_SI"],rows)
    rows=[]
    for x in [-.034,-.022,-.010,0,.010,.022,.034]:
        for w in [-.031,-.020,-.009,0,.009,.020,.031]:
            # Force required from static X,W clamps at zero motion has positive restoring slope.
            rows.append((sensor("X",x),sensor("W",w),sensor("static_X",K[0]*x+G*x*w*w),
                         sensor("static_W",K[1]*w+G*w*x*x)))
    save("static.csv",["X_V","W_V","holding_X_V","holding_W_V"],rows)
    rows=[]
    for i,axis in enumerate(("X","W")):
        for velocity in [-.12,-.08,-.04,0,.04,.08,.12]:
            for _ in range(24):
                rows.append((axis,velocity,sensor("port_"+axis,B[i]*velocity),.0002))
    save("drag.csv",["axis","reference_velocity_m_s","holding_force_V","velocity_std_m_s"],rows)
    save("metrology.csv",["name","nominal","conditional_half_width","unit"],
         [("M_X",M[0],.00064,"kg"),("M_W",M[1],.0004,"kg"),("m_y",MY,.0006,"kg"),
          ("J",J,8e-6,"kg m2"),("L",L,.0001,"m")])

def solve(state, one_way, force=None):
    def rhs(t,s):
        x,w,v,h=s
        yp=np.array([w,x])/L
        th=L/(L*L+w*w)
        thp=-2*L*w/(L*L+w*w)**2
        mass=np.diag(M)+MY*np.outer(yp,yp)
        mass[1,1]+=J*(th*th-1/L**2)
        inertial=MY*yp*2*v*h/L
        inertial[1]+=J*th*thp*h*h
        spring=np.array([0 if one_way else G*x*w*w,G*w*x*x])
        external=np.array([force(t) if force is not None else 0.,0.])
        a=np.linalg.solve(mass,external-K*s[:2]-B*s[2:]-spring-inertial)
        return np.r_[s[2:],a]
    t=np.arange(round(CFG['duration_s']*CFG['sample_rate_Hz'])+1)/CFG['sample_rate_Hz']
    sol=solve_ivp(rhs,(t[0],t[-1]),state,method='DOP853',t_eval=t,rtol=1e-11,atol=2e-13)
    if not sol.success:raise RuntimeError(sol.message)
    return t, sol.y

def main():
    D.mkdir(exist_ok=True);calibrations()
    rows=[]; replay_check={}
    for name in CFG["launches"]:
        phase={"reciprocal_phase_plus":1,"reciprocal_phase_minus":-1}.get(name,0)
        state=[.022,.012,0,phase*.11] if phase else [.030,.018,0,0]
        t,(x,w,v,h)=solve(np.array(state),name=="one_way")
        external=np.zeros_like(t)
        if name.startswith("replay"):
            reference=np.stack([x,w])
            external=-G*x*w*w
            command=CubicSpline(t,external)
            # Rerun the separate one-way device with a time-programmed lab force; it has no feedback from its simulated coordinates.
            _,(x,w,v,h)=solve(np.array(state),True,force=command)
            replay_check[name]=np.max(abs(np.stack([x,w])-reference),axis=1).tolist()
        if max(abs(x))>.040 or max(abs(w))>.050: raise ValueError("Exceeds calibrated travel on "+name)
        # A one-way plant can reproduce BOTH coordinates of a reciprocal run by applying the missing force at its carrier port.
        sensor_vals=[sensor("X",x),sensor("W",w),sensor("y",x*w/L),sensor("port_X",external),
                     sensor("port_W",np.zeros_like(t))]
        valid=np.full(len(t),int(name!="replay_unmetered"))
        if name=="replay_unmetered":sensor_vals[-2][:]=np.nan
        for i,time in enumerate(t):
            rows.append((name,time,*[a[i] for a in sensor_vals],valid[i],1))
    (D/"generator_truth.json").write_text(json.dumps({"classification":"Synthetic latent truth; unused by analysis",
        "open_loop_replay_max_coordinate_error_m":replay_check},indent=2)+"\n")
    save("observations.csv.gz",["run","t_s","X_V","W_V","y_V","port_X_V","port_W_V","port_X_valid","port_W_valid"],rows,True)

if __name__=="__main__":main()
