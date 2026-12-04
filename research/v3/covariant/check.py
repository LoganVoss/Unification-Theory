"""Matched complex-scalar preparations on an expanding Einstein branch, model units."""
import argparse
import json
from pathlib import Path

from mpmath import iv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

H_VAC, KAPPA = .1, 1.
LAMBDA = 3*H_VAC**2
DAMPING = 1.5*H_VAC
OMEGA = 49/40
MASS2 = OMEGA**2 + DAMPING**2
PERIOD = np.pi/OMEGA
A = 90/49
# Offset makes the actual launch energy AND the normalized seed mean match.
B = (-67/490)*np.exp(1j*np.arctan(DAMPING/OMEGA))
MEAN = abs(A)**2+abs(B)**2
T = np.linspace(0,3*PERIOD,1201)


def seeds(kind):
    if kind == "circle":
        return np.sqrt(MEAN), 0
    return A, B


def launch(kind, epsilon):
    a,b=seeds(kind)
    z=epsilon*(a+b)
    v=epsilon*((-DAMPING+1j*OMEGA)*a+(-DAMPING-1j*OMEGA)*b)
    if kind=="mirror":
        z,v=np.conj(z),np.conj(v)
    rho=(abs(v)**2+MASS2*abs(z)**2)/2
    hubble=np.sqrt((LAMBDA+KAPPA*rho)/3)
    return np.array([z.real,z.imag,v.real,v.imag,hubble,0.])


def history(kind, epsilon):
    def rhs(t,y):
        x,y2,v,w,h,_=y
        return [v,w,-3*h*v-MASS2*x,-3*h*w-MASS2*y2,-KAPPA*(v*v+w*w)/2,h]
    res=solve_ivp(rhs,(T[0],T[-1]),launch(kind,epsilon),t_eval=T,method="DOP853",
                  rtol=2e-13,atol=2e-15)
    assert res.success
    x,y,v,w,h,alpha=res.y
    z=x+1j*y
    velocity=v+1j*w
    speed2=abs(velocity)**2
    radius2=abs(z)**2
    rho=(speed2+MASS2*radius2)/2
    ricci=4*LAMBDA+KAPPA*(2*MASS2*radius2-speed2)
    charge=np.exp(3*alpha)*np.imag(z.conj()*velocity)
    angle=np.unwrap(np.angle(z))
    clock_integrand=np.exp(3*alpha)*radius2/charge[0]
    def clock_error(step):
        recovered=np.cumsum(np.diff(angle[::step])*(clock_integrand[step::step]+clock_integrand[:-step:step])/2)
        return float(np.max(abs(recovered-T[step::step])))
    a,b=seeds(kind)
    weakstrain=epsilon**2*np.exp(-2*DAMPING*T)*(MASS2*MEAN+2*np.real(
        (DAMPING**2+3*OMEGA**2+2j*DAMPING*OMEGA)*a*np.conj(b)*np.exp(2j*OMEGA*T)))
    weak_ricci=4*LAMBDA+KAPPA*weakstrain
    weak_error=abs(ricci-weak_ricci)
    weak_bound=4*KAPPA**2*rho[0]**2*T/H_VAC
    assert np.all(weak_error<=weak_bound+3e-13)
    summary=dict(rho_initial=rho[0],charge_initial=charge[0],
                 max_friedmann_residual=float(np.max(abs(3*h*h-LAMBDA-KAPPA*rho))),
                 max_relative_charge_drift=float(np.max(abs(charge/charge[0]-1))),
                 clock_quadrature_max_error=[clock_error(step) for step in (4,2,1)],
                 weak_ricci_error=float(np.max(weak_error)),
                 ricci_at_launch=ricci[0],null_ricci_at_launch=KAPPA*speed2[0],
                 null_ricci_min=float(np.min(KAPPA*speed2)),
                 ricci_turns=int(np.count_nonzero(np.diff(np.sign(np.diff(ricci))))),
                 redshift_one_beat=float(np.expm1(alpha[400])))
    assert summary["max_friedmann_residual"]<1e-12
    assert summary["max_relative_charge_drift"]<1e-11
    return dict(R=ricci,Rweak=weak_ricci,Rnull=KAPPA*speed2,scale=np.exp(alpha),angle=angle,
                summary=summary)



def verified_alternation():
    """Outward-rounded interval lower bounds using the analytic curvature estimate."""
    iv.dps=42
    e=iv.mpf(1)/200
    h=iv.mpf(1)/10
    d=3*h/2
    w=iv.mpf(49)/40
    m=iv.sqrt(w*w+d*d)
    a,b=iv.mpf(90)/49,-iv.mpf(67)/490
    rho=e*e*m*m*(a*a+b*b)
    times=[j*iv.pi/(2*w) for j in range(7)]
    weak=[e*e*iv.exp(-2*d*t)*(m*m*(a*a+b*b)+6*a*b*w*m*(-1)**j)
          for j,t in enumerate(times)]
    bounds=[4*rho*rho*t/h for t in times]
    margins=[(-1)**j*(weak[j+1]-weak[j])-bounds[j+1]-bounds[j] for j in range(6)]
    assert all(x>iv.mpf("0.00000398") for x in margins)
    return {"epsilon":.005,"half_period_steps":6,"certified_common_lower_margin":.00000398,
            "interval_margin_enclosures":[str(x) for x in margins]}


def main(out):
    out.mkdir(exist_ok=True,parents=True)
    epsilon=.04
    pair,circle,mirror=[history(k,epsilon) for k in ("pair","circle","mirror")]
    delta_radius2=2*epsilon**2*np.real(A*np.conj(B))
    exact_ricci=3*KAPPA*MASS2*delta_radius2
    exact_null=-KAPPA*MASS2*delta_radius2
    np.testing.assert_allclose(pair["summary"]["rho_initial"],circle["summary"]["rho_initial"],atol=1e-16)
    np.testing.assert_allclose(pair["R"][0]-circle["R"][0],exact_ricci,atol=1e-15)
    np.testing.assert_allclose(pair["Rnull"][0]-circle["Rnull"][0],exact_null,atol=1e-15)
    mirror_difference=max(np.max(abs(pair[key]-mirror[key])) for key in ("R","Rnull","scale"))
    assert mirror_difference<1e-12
    assert pair["summary"]["ricci_turns"]>=5 and circle["summary"]["ricci_turns"]==0
    weak_rows=[{"epsilon":e,"max_ricci_error":history("pair",e)["summary"]["weak_ricci_error"]}
               for e in (.04,.02,.01,.005)]
    for p,r in zip(weak_rows,weak_rows[1:]):
        r["order"]=np.log2(p["max_ricci_error"]/r["max_ricci_error"])
    assert abs(weak_rows[-1]["order"]-4)<.03
    result=dict(Lambda=LAMBDA,kappa=KAPPA,H_vac=H_VAC,mass_squared=MASS2,omega=OMEGA,epsilon=epsilon,
                prepared_relative_phase=float(np.arctan(DAMPING/OMEGA)),
                exact_launch_delta_R=exact_ricci,exact_launch_delta_Rnull=exact_null,
                mirror_max_invariant_difference=mirror_difference,
                one_beat_delta_redshift=pair["summary"]["redshift_one_beat"]-circle["summary"]["redshift_one_beat"],
                pair=pair["summary"],circle=circle["summary"],mirror=mirror["summary"],
                weak_refinement=weak_rows,analytic_oscillation_check=verified_alternation())
    (out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    names=["time","pair_R","circle_R","mirror_R","pair_R_weak","pair_Rnull","circle_Rnull",
           "pair_scale","circle_scale","pair_unwrapped_phase","circle_unwrapped_phase"]
    arrays=[T,pair["R"],circle["R"],mirror["R"],pair["Rweak"],pair["Rnull"],circle["Rnull"],
            pair["scale"],circle["scale"],pair["angle"],circle["angle"]]
    np.savetxt(out/"histories.csv",np.stack(arrays,axis=1),delimiter=",",header=",".join(names),comments="")
    fig,(ax,bx)=plt.subplots(1,2,figsize=(8.5,2.65),layout="constrained")
    for data,color,title in [(pair,"#146480","Counter-rotating"),(circle,"#bd5c34","Circular seed")]:
        ax.plot(T/PERIOD,(data["R"]-4*LAMBDA)/(KAPPA*pair["summary"]["rho_initial"]),
                color=color,lw=1.8,label=title)
    ax.plot(T/PERIOD,(pair["Rweak"]-4*LAMBDA)/(KAPPA*pair["summary"]["rho_initial"]),
            color="#596869",ls=":",lw=1.3,label="Weak-carrier limit")
    ax.set(xlabel="Proper time / seed beat period",ylabel="Ricci excess / initial matter density")
    ax.legend(frameon=False,fontsize=7)
    bx.plot(T/PERIOD,1000*(pair["scale"]-circle["scale"]),color="#146480",lw=1.8)
    bx.axhline(0,lw=.7,color="#777777")
    bx.set(xlabel="Reception time / seed beat period",ylabel="Redshift difference × 1000")
    for axis in (ax,bx): axis.spines[["top","right"]].set_visible(False)
    fig.savefig(out/"carrier_curvature.png",dpi=195,bbox_inches="tight")
    plt.close(fig)
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path(__file__).resolve().parent)
    main(parser.parse_args().out)
