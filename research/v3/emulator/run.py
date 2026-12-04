"""Reproduce the registered full-network numerical benchmark, in two stages.

    python run.py forecast
    python run.py score

The forecast stage has no access to the held-out trajectory. The score stage
checks the committed forecast and its calibration before observing the holdout.
Compare scores across numerical-library versions with floating-point tolerance.
"""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp

ROOT = Path(__file__).resolve().parent
LOCK = "9e481ac431339d224687875a0dadb190011eefc08bffcae7302f1d839020ab7f"

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

if sha(ROOT / "protocol.json") != LOCK:
    raise RuntimeError("Protocol differs from the prospectively specified file.")
PROTOCOL = json.loads((ROOT / "protocol.json").read_text())
SIM = PROTOCOL["simulation"]
WAVE = PROTOCOL["wavelength"]
EX = PROTOCOL["exchange"]
N, A = SIM["sites"], SIM["spacing"]
K, OMEGA = SIM["onsite_k"], SIM["signed_omega"]
C0, LAM = SIM["baseline_c2"], SIM["lambda"]
NU = np.sqrt(K + OMEGA**2 / 4)
BEAT = np.pi / NU
SPB = SIM["readout_samples_per_beat"]
EPS = 0.015
OUT = ROOT / "data"

def write_csv(name, labels, *values):
    np.savetxt(OUT / name, np.column_stack(values), delimiter=",", header=",".join(labels),
               comments="", fmt="%.15g")

def write_json(name, obj):
    (OUT / name).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")

def complex_noise(rng, size):
    return rng.normal(size=size) + 1j*rng.normal(size=size)

def endpoints(left, right, recoil=True):
    """Laboratory forces of one oriented edge on both of its endpoints."""
    diff, mid = right-left, (left+right)/2
    spring = (C0 + LAM*abs(mid)**2)*diff/A**2
    common = -int(recoil)*LAM*abs(diff)**2*mid/(2*A**2)
    return spring+common, -spring+common

def calibrate():
    """Independent static state/velocity preparations; return fitted parameters."""
    designs = np.random.default_rng(90412)
    err = np.random.default_rng(3174701)
    z, v = (complex_noise(designs, 40) for _ in range(2))
    accel = -K*z - 1j*OMEGA*v - SIM["lab_drag"]*v + 0.0001*complex_noise(err, len(v))
    model = np.stack([-z, -1j*v, -v], axis=1)
    design = np.vstack([model.real, model.imag])
    k, omega, drag = np.linalg.lstsq(design, np.r_[accel.real,accel.imag], rcond=None)[0]
    write_csv("site_calibration.csv", ["x","y","vx","vy","ax","ay"],
              z.real,z.imag,v.real,v.imag,accel.real,accel.imag)
    mid = complex_noise(designs, 48)/1.5
    diff = complex_noise(designs, 48)
    left, right = endpoints(mid-diff/2,mid+diff/2)
    left += .0001*complex_noise(err, len(left))
    right += .0001*complex_noise(err, len(right))
    obs = left-right
    cols = np.stack([2*diff/A**2,2*diff*abs(mid)**2/A**2], axis=1)
    design = np.vstack([cols.real,cols.imag])
    c2, lam = np.linalg.lstsq(design,np.r_[obs.real,obs.imag],rcond=None)[0]
    reg = -abs(diff)**2*mid/A**2
    lam_mid = np.vdot(reg,left+right).real/np.vdot(reg,reg).real
    write_csv("edge_calibration.csv",
              ["mid_x","mid_y","diff_x","diff_y","FLx","FLy","FRx","FRy"],
              mid.real,mid.imag,diff.real,diff.imag,left.real,left.imag,right.real,right.imag)
    return dict(k=k, omega=omega, drag=drag, c2=c2, lam=lam, lam_sum=lam_mid,
                nu=np.sqrt(k+omega**2/4))

def simulate_frame(initial_position, initial_velocity, omega, time, recoil=True, tight=False):
    """Integrate every lab coordinate. No Fourier model or stripe equations in the RHS."""
    def rhs(_, y):
        z, v = y[:N], y[N:]
        left, right = endpoints(z, np.roll(z,-1), recoil)
        accel = -K*z - 1j*omega*v - SIM["lab_drag"]*v + left + np.roll(right,1)
        return np.r_[v, accel]
    sol = solve_ivp(rhs,(time[0],time[-1]),np.r_[initial_position,initial_velocity],
                    method="DOP853",t_eval=time,rtol=3e-12 if tight else 3e-10,
                    atol=3e-14 if tight else 3e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:N],sol.y[N:]

def times(beats):
    return np.arange(beats*SPB+1)*(BEAT/SPB)

def read_frame(position, velocity, time, omega_read):
    phase = np.exp(.5j*omega_read*time)
    return position*phase,(velocity+.5j*omega_read*position)*phase

def kappa(mode):
    return 2*np.sin(np.pi*mode/N)/A

def mode_trace(time, mode, launch, carrier, omega_read, tight=False):
    a, b = 1.35, .55*np.exp(.38j)
    if carrier == "circle":
        a, b = np.hypot(abs(a),abs(b)), 0
    pattern = np.cos(2*np.pi*mode*np.arange(N)/N)
    q = (a+b) + EPS*launch[0]*pattern
    p = 1j*NU*(a-b) + EPS*launch[1]*pattern
    lab_q, lab_p, omega = q.astype(complex), p-.5j*OMEGA*q, OMEGA
    if carrier == "mirror":
        lab_q, lab_p, omega = lab_q.conj(),lab_p.conj(),-omega
        omega_read = -omega_read
    z, v = simulate_frame(lab_q,lab_p,omega,time,tight=tight)
    q, _ = read_frame(z,v,time,omega_read)
    return (pattern @ q.real) / (EPS*np.dot(pattern,pattern))

def fit_stiffness(time, observations, nu):
    # The compact window and its first derivative vanish at its endpoints.
    r, stride = 56, 30
    u = np.arange(-r,r+1)/r
    w = (1-u*u)**3
    w2 = (-6+36*u*u-30*u**4)/(r*(time[1]-time[0]))**2
    weights = np.ones(2*r+1)
    weights[1:-1:2],weights[2:-1:2] = 4,2
    weights *= (time[1]-time[0])/3
    basis = harmonic_basis(time,nu)
    design, targets = [], []
    for obs in observations:
        for center in range(r,len(time)-r,stride):
            ix = slice(center-r,center+r+1)
            design.append(kappa(WAVE["train_mode"])**2 * (basis[:,ix]@(weights*w*obs[ix])))
            targets.append(-(weights*(w2+nu*nu*w))@obs[ix])
    design = np.array(design)
    fit = np.linalg.lstsq(design,targets,rcond=None)[0]
    constant = np.linalg.lstsq(design[:,:1],targets,rcond=None)[0][0]
    return fit, constant, np.linalg.cond(design)

def harmonic_basis(t,nu):
    return np.array([np.ones_like(t),np.cos(2*nu*t),np.sin(2*nu*t)])

def train(cal,carrier,seed):
    time = times(WAVE["train_beats"])
    rng = np.random.default_rng(seed)
    clean = np.array([mode_trace(time,WAVE["train_mode"],ic,carrier,cal["omega"])
                      for ic in WAVE["train_initial_q_p"]])
    samples = clean + rng.normal(0,.01,clean.shape)
    write_csv("training_"+carrier+".csv",["time","clean_1","clean_2","sample_1","sample_2"],
              time,*clean,*samples)
    return fit_stiffness(time,samples,cal["nu"])

def forecast_trace(time, theta, nu):
    # Separate RHS and state dimension from the laboratory-frame data generator.
    def rhs(t,y):
        c = theta @ harmonic_basis(t,nu)
        return (y[1],-(nu*nu+kappa(WAVE["holdout_mode"])**2*c)*y[0])
    sol = solve_ivp(rhs,(time[0],time[-1]),WAVE["holdout_initial_q_p"],t_eval=time,
                    method="DOP853",rtol=1e-12,atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[0]

def forecast():
    cal = calibrate()
    theta, constant, condition = train(cal,"base",3174702)
    t = times(WAVE["holdout_beats"])
    pred = forecast_trace(t,theta,cal["nu"])
    flat = forecast_trace(t,np.array([constant,0,0]),cal["nu"])
    write_csv("forecast.csv",["time","harmonic_forecast","constant_forecast"],t,pred,flat)
    write_json("forecast_record.json",dict(
        protocol_sha256=LOCK,forecast_sha256=sha(OUT/"forecast.csv"),calibration=cal,
        theta=theta.tolist(),constant=constant,design_condition=condition,
        train_kappa=kappa(WAVE["train_mode"]),holdout_kappa=kappa(WAVE["holdout_mode"])))
    print("Forecast SHA-256",sha(OUT/"forecast.csv"))

def stripe(cal, time, recoil):
    x, px, w, pw = EX["initial_corot_X_p_W_p"]
    pattern = (-1.)**np.arange(N)
    q, p = x+w*pattern,px+pw*pattern
    z, v = simulate_frame(q.astype(complex),p-.5j*OMEGA*q,OMEGA,time,recoil=recoil)
    q, p = read_frame(z,v,time,cal["omega"])
    return np.array([q.real.mean(axis=0),p.real.mean(axis=0),
                     (pattern@q.real)/N,(pattern@p.real)/N])

def energy(cal,state):
    x,px,w,pw = state
    q2 = 4/A**2
    ec = .5*(px**2+cal["nu"]**2*x**2)
    ew = .5*(pw**2+(cal["nu"]**2+q2*(cal["c2"]+cal["lam"]*x*x))*w*w)
    power = cal["lam"]*q2*x*px*w*w
    return ec,ew,power

def energy_drift(cal,state):
    ec,ew,_ = energy(cal,state)
    total = ec+ew
    return np.max(np.abs(total/total[0]-1))

def stripe_analysis(cal):
    time = times(EX["beats"])
    diag, draws = {}, []
    for arm,mechanical,seed in [("intact",True,3174706),("deleted",False,3174707)]:
        state = stripe(cal,time,mechanical)
        ec,ew,power = energy(cal,state)
        e0 = ec[0]+ew[0]
        integ = cumulative_trapezoid(power,time,initial=0)
        peak = np.argmax(ew-ew[0])
        rng = np.random.default_rng(seed)
        sample_drifts = np.array([energy_drift(cal,state+rng.normal(0,.001,state.shape))
                                  for _ in range(200)])
        draws.append(sample_drifts)
        diag[arm] = dict(energy_gain_peak=(ew[peak]-ew[0])/e0,at_beat=time[peak]/BEAT,
                         carrier_change_at_peak=(ec[peak]-ec[0])/e0,
                         max_budget_residual=energy_drift(cal,state),
                         max_flux_integral_residual=np.max(np.abs(ew-ew[0]-integ))/e0,
                         classifications=int(np.sum(sample_drifts>.03)),
                         readout_draws=len(sample_drifts),
                         drift_quantiles=np.quantile(sample_drifts,[.025,.5,.975]).tolist())
        write_csv("stripe_"+arm+".csv",["time","X","pX","W","pW","Ec","Ew","power","cum_flux"],
                  time,*state,ec,ew,power,integ)
    write_csv("deletion_test.csv",["replicate","intact_max_budget_residual",
                                  "deleted_max_budget_residual"],np.arange(200),*draws)
    return diag

def score():
    record = json.loads((OUT/"forecast_record.json").read_text())
    if sha(OUT/"forecast.csv")!=record["forecast_sha256"] or record["protocol_sha256"]!=LOCK:
        raise RuntimeError("Forecast record or protocol has changed.")
    t,pred,flat = np.loadtxt(OUT/"forecast.csv",delimiter=",",skiprows=1).T
    cal = record["calibration"]
    opt = (WAVE["holdout_mode"],WAVE["holdout_initial_q_p"],"base",cal["omega"])
    # Registered time grid avoids tiny differences introduced by CSV rounding.
    clean = mode_trace(times(WAVE["holdout_beats"]),*opt)
    sample = clean+np.random.default_rng(3174703).normal(0,.01,len(clean))
    refined = mode_trace(times(WAVE["holdout_beats"]),*opt,tight=True)
    def nrmse(fit,y):
        return np.linalg.norm(fit-y)/np.linalg.norm(y)
    scores = dict(harmonic=nrmse(pred,sample),constant=nrmse(flat,sample),
                  harmonic_clean=nrmse(pred,clean),constant_clean=nrmse(flat,clean),
                  solver_refinement=nrmse(refined,clean))
    write_csv("holdout.csv",["time","clean","sample","harmonic","constant"],
              t,clean,sample,pred,flat)
    circle = train(cal,"circle",3174704)[0]
    mirror = train(cal,"mirror",3174705)[0]
    theta = np.array(record["theta"])
    wave_basis = harmonic_basis(times(WAVE["train_beats"]),cal["nu"])
    controls = dict(circle_theta=circle.tolist(),mirror_theta=mirror.tolist(),
                    circular_fraction=np.linalg.norm(circle[1:])/circle[0],
                    base_fraction=np.linalg.norm(theta[1:])/theta[0],
                    mirror_difference=np.max(np.abs((mirror-theta)@wave_basis))/theta[0])
    stripe_results = stripe_analysis(cal)
    intact,deleted = stripe_results["intact"],stripe_results["deleted"]
    truth = dict(k=K,omega=OMEGA,drag=0,c2=C0,lam=LAM,lam_sum=LAM)
    gates = {
        "site_and_edge_calibration":all(abs(truth[key]-cal[key])<.005 for key in truth),
        "heldout_absolute":scores["harmonic"]<.06,
        "heldout_relative":scores["harmonic"]<.60*scores["constant"],
        "beat_detected":controls["base_fraction"]>.15,
        "circle_null":controls["circular_fraction"]<.02,
        "mirror_null":controls["mirror_difference"]<.02,
        "gain":intact["energy_gain_peak"]>.05,
        "conservation":intact["max_budget_residual"]<.01,
        "flux_integral":intact["max_flux_integral_residual"]<.002,
        "deletion_sensitivity":deleted["classifications"]>=190,
        "false_alarms":intact["classifications"]<=10}
    write_json("scores.json",dict(forecast=record,wavelength=scores,controls=controls,
                                  exchange=stripe_results,
                                  gates={key:bool(val) for key,val in gates.items()}))
    plot(record,controls)
    print(json.dumps(json.loads((OUT/"scores.json").read_text()),indent=2))

def plot(record,controls):
    plt.rcParams.update({"font.size":8.5, "axes.spines.top":False, "axes.spines.right":False})
    fig, axs = plt.subplots(2,2,figsize=(8.1,5.25),layout="constrained")
    teal, orange, gray = "#006A78","#B74925","#6E7781"
    time,clean,sample,pred,flat = np.loadtxt(OUT/"holdout.csv",delimiter=",",skiprows=1).T
    ax=axs[0,0]
    ax.plot(time[::8]/BEAT,sample[::8],".",ms=2.8,color=gray,label="Network readout")
    ax.plot(time/BEAT,pred,color=teal,lw=1.4,label="Beat forecast")
    ax.plot(time/BEAT,flat,"--",color=orange,lw=1.3,label="Constant forecast")
    ax.set(xlabel="Time (carrier beats)",ylabel="Normalized probe",xlim=(0,6))
    ax.legend(fontsize=7,loc="lower left",ncol=1)
    ax=axs[0,1]
    t = np.linspace(0,2*BEAT,321)
    basis = harmonic_basis(t,record["calibration"]["nu"])
    ax.plot(t/BEAT,record["theta"]@basis,color=teal,lw=2.7,label="Two modes")
    ax.plot(t/BEAT,controls["mirror_theta"]@basis,"--",color="black",lw=1,label="Mirror")
    ax.plot(t/BEAT,controls["circle_theta"]@basis,color=orange,lw=1.5,label="Single mode")
    ax.set(xlabel="Time (carrier beats)",ylabel="Recovered stiffness")
    ax.legend(fontsize=7,loc="upper right")
    ax=axs[1,0]
    for arm,style in [("intact","-"),("deleted","--")]:
        data=np.loadtxt(OUT/("stripe_"+arm+".csv"),delimiter=",",skiprows=1).T
        t,ec,ew=data[0],data[5],data[6]
        e0=ec[0]+ew[0]
        ax.plot(t/BEAT,(ew-ew[0])/e0,style,color=teal,lw=1.15,label="Probe, "+arm)
        ax.plot(t/BEAT,(ec-ec[0])/e0,style,color=orange,lw=1.15,label="Carrier, "+arm)
    ax.set(xlabel="Time (carrier beats)",ylabel="Energy change / initial total")
    ax.legend(fontsize=7,loc="upper left",ncol=2)
    ax=axs[1,1]
    _,intact,deleted=np.loadtxt(OUT/"deletion_test.csv",delimiter=",",skiprows=1).T
    frac=(np.arange(len(intact))+.5)/len(intact)
    for values,col,label in [(intact,teal,"Intact force"),(deleted,orange,"Deleted recoil")]:
        ax.plot(np.sort(values),frac,color=col,lw=2,label=label)
    ax.axvline(.03,color=gray,lw=1,linestyle="--",label="Decision threshold")
    ax.set(xscale="log",xlabel="Maximum energy drift / initial total",ylabel="Cumulative fraction")
    ax.legend(fontsize=7,loc="center")
    for ax,title in zip(axs.flat,["a   Withheld wavelength","b   Symmetry controls",
                                  "c   Energy transfer","d   Noisy recoil-deletion test"]):
        ax.set_title(title,loc="left",fontsize=10,fontweight="bold")
        ax.grid(alpha=.15)
    fig.savefig(ROOT/"emulator.png",dpi=210)
    plt.close(fig)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=["forecast","score"])
    stage = parser.parse_args().stage
    OUT.mkdir(exist_ok=True)
    if stage=="forecast":
        forecast()
    else:
        score()
