"""Test the predicted continuum rays with finite-bandwidth lattice wave packets.

The field is propagated through its exact lattice Fourier-mode equations; the
packet position is then estimated from the first circular moment of |u|².
"""
import json
import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp

from model_study import (NU, PERIOD, DATA, FIG, REFERENCE, BLUE, GOLD, GRAY,
                         coefficients, save_csv, style)
import matplotlib.pyplot as plt


def propagate_packet(q,time,constant=False):
    length=16*np.pi
    nodes=8*q*q
    a=length/nodes
    delta_k=2*np.pi/length
    k=q+delta_k*np.arange(-16,17)
    kappa=2*np.sin(k*a/2)/a
    initial=np.exp(-.25*((k-q)/.5)**2).astype(complex)
    mean,harmonic=coefficients(REFERENCE)
    if constant:
        harmonic=0.
    def stiffness(t):
        return mean+harmonic*np.cos(2*NU*t)
    omega0=np.sqrt(NU**2+stiffness(0)*kappa**2)
    initial_vector=np.r_[initial,-1j*omega0*initial]
    modes=len(k)
    def rhs(t,y):
        return np.r_[y[modes:],-(NU**2+stiffness(t)*kappa**2)*y[:modes]]
    result=solve_ivp(rhs,(time[0],time[-1]),initial_vector,t_eval=time,
                     method="DOP853",rtol=2e-11,atol=2e-13)
    if not result.success:
        raise RuntimeError(result.message)
    field=result.y[:modes]
    def centroid(amplitudes):
        moment=np.sum(amplitudes[:-1]*np.conj(amplitudes[1:]),axis=0)
        return np.unwrap(np.angle(moment))/delta_k
    position=centroid(field)
    c=stiffness(time)
    ray=cumulative_trapezoid(np.sqrt(c),time,initial=0)
    kap=2*np.sin(q*a/2)/a
    vg=c*np.sin(q*a)/(a*np.sqrt(NU**2+c*kap**2))
    group=cumulative_trapezoid(vg,time,initial=0)
    summary={"central_k":q,"N_x":nodes,"a":a,"central_ka":q*a,
             "ray_final":ray[-1],"centroid_final":position[-1],
             "fractional_final_centroid_lag":(ray[-1]-position[-1])/ray[-1],
             "max_fractional_difference_from_integrated_frozen_group":max(abs(position-group))/ray[-1]}
    if constant:
        exact=initial[:,None]*np.exp(-1j*omega0[:,None]*time)
        summary["max_abs_static_centroid_vs_exact"]=max(abs(position-centroid(exact)))
    return position,ray,group,summary


def main():
    time=np.linspace(0,PERIOD,601)
    summaries=[]
    cols=[time]
    header=["t"]
    style()
    fig,ax=plt.subplots(1,2,figsize=(7.5,2.9),layout="constrained")
    colors=plt.cm.viridis(np.linspace(.07,.83,4))
    for q,color in zip((8,16,32,64),colors):
        centroid,ray,group,numbers=propagate_packet(q,time)
        static=propagate_packet(q,time,constant=True)[-1]
        numbers["max_abs_static_centroid_vs_exact"]=static["max_abs_static_centroid_vs_exact"]
        summaries.append(numbers)
        cols.extend([centroid,group])
        header.extend([f"centroid_k{q}",f"frozen_group_k{q}"])
        ax[0].plot(time/PERIOD,ray-centroid,label=f"k = {q}",color=color,lw=1.6)
    save_csv(DATA/"model_packets.csv",header+["continuum_ray"],cols+[ray])
    ks=np.array([r["central_k"] for r in summaries],dtype=float)
    lag=np.array([r["fractional_final_centroid_lag"] for r in summaries])
    slope=np.diff(np.log(lag))/np.log(2)
    ax[0].set(xlabel="Time / carrier beat",ylabel="Continuum ray minus packet position")
    ax[0].set_title("a   Propagation lag")
    ax[0].legend(fontsize=8,ncol=2)
    ax[1].loglog(ks,lag*100,"o-",color=BLUE,lw=1.6,ms=5,label="Simulated field")
    ax[1].loglog(ks,100*lag[0]*(ks/ks[0])**-2,ls=":",color=GOLD,label="Inverse-square slope")
    ax[1].set(xticks=ks,xticklabels=[str(int(k)) for k in ks],xlabel="Central wavenumber k",
              ylabel="Final fractional lag (%)")
    ax[1].minorticks_off()
    ax[1].set_title("b   Refining the carrier wave and mesh")
    ax[1].legend(fontsize=8)
    for axis in ax: axis.grid(axis="y",alpha=.12)
    fig.savefig(FIG/"model_packets.png",dpi=240,bbox_inches="tight")
    plt.close(fig)
    summary={"settings":{"periodic_length":16*np.pi,"mode_offsets":list(range(-16,17)),
                         "k_spacing":.125,"gaussian_sigma_k":.5,
                         "node_relation":"N_x = 8 k^2", "time_range":[0.,PERIOD]},
             "runs":summaries,"successive_log2_lag_ratios":slope.tolist()}
    (DATA/"model_packets_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    assert np.min(-slope)>1.9 and np.max(-slope)<2.1
    assert all(r["max_abs_static_centroid_vs_exact"]<1e-8 for r in summaries)
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
