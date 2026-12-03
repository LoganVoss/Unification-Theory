"""Intrinsic radial metric dynamics and null geodesic deviation of the oscillator array.

Run from any working directory with NumPy, SciPy, SymPy and Matplotlib.
All dimensional quantities are in the normalized coordinates of the model.
"""
from pathlib import Path
import json

import numpy as np
from scipy.integrate import solve_ivp, quad, cumulative_trapezoid
import sympy as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]
DATA, FIGURES = ROOT / "data", ROOT / "figures"
NU, FLOOR, LAM = 49 / 40, 1., 1.
BEAT = np.pi / NU
A, B = 90 / 49, -67 / 490
Q = 1.5996851486045958
COLOR, WARM, GRAY = "#0d6882", "#ba5133", "#526373"


def save_csv(name, header, values):
    np.savetxt(DATA / name, np.column_stack(values), delimiter=",",
               header=header, comments="", fmt="%.13g")


def verify_field_equations():
    """Euler-Lagrange variations directly on the polar action at D>0."""
    t, x, y = coords = sp.symbols("t x y")
    floor, lam, nu = sp.symbols("c lambda nu", positive=True)
    c = sp.Function("C")(*coords)
    theta = sp.Function("theta")(*coords)
    d = c - floor
    grad_c2 = sum(c.diff(i)**2 for i in (x,y))
    grad_phi2 = sum(theta.diff(i)**2 for i in (x,y))
    phase_kinetic = theta.diff(t)**2 - c*grad_phi2
    density = (c.diff(t)**2-c*grad_c2)/(8*lam*d) + d*(phase_kinetic-nu**2)/(2*lam)
    def variation(field):
        return sum(density.diff(field.diff(coord)).diff(coord) for coord in coords)-density.diff(field)
    geom = (c.diff(t,2)-c*(c.diff(x,2)+c.diff(y,2))-
            (c.diff(t)**2-floor*grad_c2)/(2*d)+2*nu**2*d-
            2*d*(theta.diff(t)**2-(c+d)*grad_phi2))
    phase = (d*theta.diff(t)).diff(t) - sum((c*d*theta.diff(i)).diff(i) for i in (x,y))
    for difference in (4*lam*d*variation(c)-geom,lam*variation(theta)-phase):
        assert sp.simplify(difference) == 0
    # Independent geometric differentiation of diag(-C(t)^2,C(t),C(t)).
    c = sp.Function("C")(t)
    metric = sp.diag(-c**2,c,c)
    inverse = metric.inv()
    gamma = [[[sp.simplify(sum(inverse[a,i]*(sp.diff(metric[i,d],coords[b])+
                         sp.diff(metric[i,b],coords[d])-sp.diff(metric[b,d],coords[i]))
                         for i in range(3))/2) for d in range(3)] for b in range(3)] for a in range(3)]
    ricci = sp.Matrix(3,3,lambda b,d: sp.simplify(sum(
        sp.diff(gamma[a][b][d],coords[a])-sp.diff(gamma[a][a][b],coords[d])+
        sum(gamma[a][a][k]*gamma[k][b][d]-gamma[a][d][k]*gamma[k][a][b] for k in range(3))
        for a in range(3))))
    h_tau = c.diff(t)/(2*c**2)
    # Choose P=1. In lab coordinates k^t=C^-3/2 and k^x=C^-1.
    null_projection = sp.simplify(ricci[0,0]/c**3 + ricci[1,1]/c**2)
    assert sp.simplify(null_projection + h_tau.diff(t)/c**2) == 0
    return {"radial_EL_residual":"0", "phase_EL_residual":"0",
            "geometric_null_projection_residual":"0"}


def free_carrier(t, a, b):
    """Parallel rotating frame. The amplitudes in the three experiments are real."""
    x = a*np.exp(1j*NU*t) + b*np.exp(-1j*NU*t)
    v = 1j*NU*(a*np.exp(1j*NU*t)-b*np.exp(-1j*NU*t))
    c = FLOOR + LAM*np.abs(x)**2
    cd = 2*LAM*np.real(np.conjugate(x)*v)
    cdd = 2*LAM*(np.abs(v)**2-NU**2*np.abs(x)**2)
    return x, v, c, cd, cdd


def optics(name, a, b):
    """Independent null Jacobi ODE, Ricci contraction and optical sum rule."""
    time = np.linspace(0,BEAT,801)
    x,v,c,cd,cdd = free_carrier(time,a,b)
    x0,v0=x[0],v[0]
    angular = (x0.conjugate()*v0).imag
    energy = (abs(v0)**2+NU**2*abs(x0)**2)/2
    d = c-FLOOR
    constraint = cd**2-8*LAM*energy*d+4*NU**2*d**2+4*LAM**2*angular**2
    nul = -cdd/(2*c**4)+cd**2/c**5
    ric = 2*cdd/c**3-2.5*cd**2/c**4
    def values(t):
        _,_,C,P,V = free_carrier(t,a,b)
        rkk = -V/(2*C**4)+P**2/C**5
        return float(C),float(P),float(rkk)
    def quad_fn(fn):
        return quad(lambda t: fn(*values(t)),0,BEAT,epsabs=2e-12,epsrel=5e-14)[0]
    ric_integral = quad_fn(lambda c,cd,rkk: rkk*c**1.5)
    signed_square = quad_fn(lambda c,cd,rkk: -cd**2/(4*c**3.5))
    travel = quad_fn(lambda c,cd,rkk: np.sqrt(c))
    affine_length = quad_fn(lambda c,cd,rkk: c**1.5)
    proper_time = quad_fn(lambda c,cd,rkk: c)
    def jacobi(t,u):
        C,_,rkk=values(t)
        # State columns are transverse separation and affine derivative (P=1).
        return (C**1.5*(np.array([[0,1],[-rkk,0]])@u.reshape(2,2))).ravel()
    sol=solve_ivp(jacobi,[0,BEAT],np.eye(2).ravel(),method="DOP853",
                  rtol=2e-12,atol=2e-14,t_eval=time)
    assert sol.success
    m=sol.y.T.reshape(-1,2,2)
    predict=np.array([[1,c[0]*travel],[0,1]])
    shear_error=float(np.max(abs(m[-1]-predict)))
    assert max(abs(constraint))<2e-11 and abs(ric_integral-signed_square)<3e-12
    assert shear_error<3e-9
    rows=(time, c, cd, cdd, ric, nul, cumulative_trapezoid(nul*c**1.5,time,initial=0),
          m[:,0,0],m[:,0,1],m[:,1,0],m[:,1,1])
    save_csv("radial_optics_"+name+".csv",
             "t,C,C_t,C_tt,R,Rkk_P1,integral_Rkk_ds_trapezoid,j11,j12,j21,j22",rows)
    return {"modes":[a,b],"charge":float(angular),"energy":float(energy),"min_C":float(min(c)),
            "max_C":float(max(c)),"min_R":float(min(ric)),"max_R":float(max(ric)),
            "max_abs_squared_constraint":float(max(abs(constraint))),
            "null_Ricci_integral":ric_integral,"negative_square_integral":signed_square,
            "affine_beat_P1":affine_length,"proper_time_beat":proper_time,
            "one_beat_ray_distance":travel,"predicted_shear":float(predict[0,1]),
            "integrated_jacobi_map":m[-1].tolist(),"jacobi_map_max_error":shear_error,
            "max_positive_periodic_jacobi_error":float(np.max(abs(m[:,0,0]-np.sqrt(c/c[0]))))}, rows


def raw_stripe_rhs(t,u):
    x,xd,w,wd = u
    return [xd,-(NU**2+Q*LAM*abs(w)**2)*x,wd,-(NU**2+Q*(FLOOR+LAM*abs(x)**2))*w]


def bilinears(u):
    x,xd,w,wd=u
    d, m = LAM*abs(x)**2, LAM*abs(w)**2
    a, b = NU**2+Q*m, NU**2+Q*(FLOOR+d)
    return np.array([d,2*LAM*(x.conjugate()*xd).real,2*(LAM*abs(xd)**2-a*d),
                     m,2*LAM*(w.conjugate()*wd).real,2*(LAM*abs(wd)**2-b*m)])


def metric_stripe_rhs(t,u):
    d,rd,dd,m,rm,mm=u
    return [rd,dd,-4*(NU**2+Q*m)*rd-2*Q*rm*d,
            rm,mm,-4*(NU**2+Q*(FLOOR+d))*rm-2*Q*rd*m]


def stripe_case(name,initial,tol=6e-12,beats=10):
    time = np.linspace(0,beats*BEAT,1801)
    kw=dict(t_eval=time,method="DOP853",rtol=tol,atol=tol/100)
    cart=solve_ivp(raw_stripe_rhs,(0,time[-1]),initial,**kw)
    geo=solve_ivp(metric_stripe_rhs,(0,time[-1]),bilinears(initial),**kw)
    assert cart.success and geo.success
    reference=bilinears(cart.y)
    d,rd,dd,m,rm,mm=geo.y
    a,b=NU**2+Q*m,NU**2+Q*(FLOOR+d)
    jx=(initial[0].conjugate()*initial[1]).imag
    jw=(initial[2].conjugate()*initial[3]).imag
    cx=2*d*dd-rd**2+4*a*d**2-4*LAM**2*jx**2
    cw=2*m*mm-rm**2+4*b*m**2-4*LAM**2*jw**2
    energy=(dd+mm+4*NU**2*(d+m)+4*Q*FLOOR*m+6*Q*d*m)/(4*LAM)
    E0=(abs(initial[1])**2+NU**2*abs(initial[0])**2 + abs(initial[3])**2+
        (NU**2+Q*(FLOOR+LAM*abs(initial[0])**2))*abs(initial[2])**2)/2
    # The truly independent baseline keeps the matter source entirely switched off.
    unforced = initial[0]*np.cos(NU*time)+initial[1]*np.sin(NU*time)/NU
    bare = FLOOR+LAM*abs(unforced)**2
    if name=="balanced":
        crossings=int(np.count_nonzero(np.signbit(cart.y[0,:-1].real)!=np.signbit(cart.y[0,1:].real)))
    else:
        crossings=None
    summary={"beats":beats,"charge_X":float(jx),"charge_W":float(jw),
             "X_W_launch":[[float(z.real),float(z.imag)] for z in initial],
             "metric_min_sampled":float(np.min(FLOOR+d)),
             "max_C_error":float(np.max(abs(d-reference[0]))),
             "max_M_error":float(np.max(abs(m-reference[3]))),
             "max_all_six_state_errors":float(np.max(abs(geo.y-reference))),
             "max_C_departure_unloaded":float(np.max(abs(FLOOR+d-bare))),
             "absolute_Casimir_residual_X":float(max(abs(cx))),
             "absolute_Casimir_residual_W":float(max(abs(cw))),
             "energy_drift_fraction":float(max(abs(energy-E0))/E0),
             "cartesian_X_zero_crossings":crossings,"rtol":tol}
    assert max(summary["max_C_error"],summary["max_M_error"])<3e-7
    assert summary["energy_drift_fraction"]<3e-9
    return summary,(time,reference[0]+FLOOR,d+FLOOR,m,bare,energy/E0)


def figures(opt,motion):
    plt.rcParams.update({"font.size":9,"axes.titlesize":10,"axes.spines.top":False,
                         "axes.spines.right":False,"savefig.facecolor":"white"})
    fig,ax=plt.subplots(1,3,figsize=(9.25,2.95),layout="constrained")
    t,c,cd,cdd,ric,nul,integ,j11,j12,j21,j22 = opt["reference"]
    ax[0].plot(t/BEAT,c,color=COLOR,lw=2)
    ax[0].set(xlabel="Time / radial beat",ylabel="Metric coefficient  C",title="a   Reconstructed geometry")
    ax[1].plot(t/BEAT,nul,color=COLOR,lw=1.8)
    ax[1].axhline(0,color=GRAY,lw=.6)
    ax[1].fill_between(t/BEAT,nul,0,where=nul<0,color=WARM,alpha=.26)
    ax[1].set(xlabel="Time / radial beat",ylabel="Null Ricci contraction",title="b   Alternating null focusing")
    ax[2].plot(t/BEAT,j12,color=COLOR,lw=2,label="Integrated Jacobi equation")
    displacement=cumulative_trapezoid(np.sqrt(c),t,initial=0)
    ax[2].scatter((t/BEAT)[::80],(np.sqrt(c[0]*c)*displacement)[::80],facecolors="white",s=14,
                 edgecolors=WARM,label="From ray distance",zorder=4)
    ax[2].set(xlabel="Time / radial beat",ylabel="Transverse Jacobi response",title="c   Separation from initial tilt")
    ax[2].legend(fontsize=7,frameon=False)
    for axis in ax:axis.grid(axis="y",alpha=.18)
    fig.savefig(FIGURES/"radial_optics.png",dpi=240,bbox_inches="tight");plt.close(fig)
    fig,ax=plt.subplots(1,2,figsize=(8.75,3.05),layout="constrained")
    for axis,(name,rows) in zip(ax,motion.items()):
        t,cr,cm,m,bare,e=rows
        mask=t<=4*BEAT
        axis.plot(t[mask]/BEAT,cr[mask],color=COLOR,label="Original displacement equations",lw=2)
        axis.plot(t[mask]/BEAT,bare[mask],color=GRAY,ls=":",label="Unloaded carrier")
        n=np.flatnonzero(mask)[::30]
        axis.scatter(t[n]/BEAT,cm[n],s=16,facecolors="none",edgecolors=WARM,
                     label="Metric + wave intensity",zorder=5)
        axis.set(xlabel="Time / reference beat",ylabel="Bond coefficient  C",title=
                 "a   Nonzero angular momenta" if name=="charged" else "b   Carrier zeros crossed")
        axis.grid(axis="y",alpha=.18)
    fig.legend(*ax[0].get_legend_handles_labels(),loc="outside lower center",ncols=3,fontsize=7.7,frameon=False)
    fig.savefig(FIGURES/"radial_stripe.png",dpi=240,bbox_inches="tight");plt.close(fig)


def main():
    DATA.mkdir(exist_ok=True);FIGURES.mkdir(exist_ok=True)
    results={"units":"normalized","settings":{"lambda":LAM,"floor":FLOOR,"nu":NU,
             "null_affine_momentum_P":1,"stripe_Q":Q},"symbolic":verify_field_equations()}
    opt={}
    results["optics"]={}
    for name,a,b in (("reference",A,B),("balanced",1.,1.),("circular",float(np.hypot(A,B)),0.)):
        r,rows=optics(name,a,b)
        results["optics"][name]=r
        opt[name]=rows
    result_cases={};motion={}
    for name,init in (("charged", np.array([A+B,1j*NU*(A-B),.28+.11j,-.09+.21j],complex)),
                      ("balanced", np.array([2.,0.,.12,.38],complex))):
        full,rows=stripe_case(name,init)
        coarse,_=stripe_case(name,init,tol=2e-10)
        full["coarse_metric_error"]=coarse["max_C_error"]
        result_cases[name]=full
        motion[name]=rows
        save_csv("radial_stripe_"+name+".csv","t,C_cartesian,C_metric,M_metric,C_unloaded,E_over_initial",rows)
    results["stripe"]=result_cases
    figures(opt,motion)
    (DATA/"radial_summary.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    print(json.dumps(results,indent=2))

if __name__=="__main__":
    main()
