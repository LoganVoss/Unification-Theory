"""Self-sourced Poisson response of equal-frequency waves on the nonlinear lattice.

The predictor operates on mode labels alone. The measurement integrates the full
midpoint force and uses only the simulated oscillator displacements in the fit.
"""
from pathlib import Path
import csv
import json
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
NU = 49 / 40
N = 24
A = 2 * np.pi / N
K1 = np.array([3, 2])
X, Y = np.meshgrid(A * np.arange(N), A * np.arange(N), indexing="ij")
CBASE = 1.0
LAM = 1.0
TEAL, RED, BLUE = "#087b78", "#b3462b", "#174c81"


def wave(k):
    return np.exp(1j * (k[0] * X + k[1] * Y))


def kappa2(k):
    return 4 * np.sum(np.sin(.5 * A * k)**2) / A**2


def edge_force(w):
    """Exact force on the background plus waves. Last two indices are space."""
    result = np.zeros_like(w)
    for axis in (-2, -1):
        other = np.roll(w, -1, axis=axis)
        mid = .5 * (w + other)
        difference = other - w
        direct = (CBASE + LAM * abs(mid)**2) * difference / A**2
        common = -.5 * LAM * mid * abs(difference)**2 / A**2
        result += direct + common + np.roll(common - direct, 1, axis=axis)
    return result


def force_energy(w, v):
    # Conserved in the frame rotating with the circular carrier.
    energy = .5 * np.mean(abs(v)**2, axis=(-2,-1))
    for axis in (-2,-1):
        other = np.roll(w,-1,axis=axis)
        energy += .5 * np.mean((CBASE + LAM * abs(.5*(w+other))**2)
                               * abs(other-w)**2 / A**2, axis=(-2,-1))
    return energy


def probe_trace(left, right, delta=2e-5):
    """Probe one bond at a time, vectorizing independent repeat preparations.

    Displace its right endpoint in each real polarization; measure the change
    in force on the left endpoint. Other incident forces cancel in this
    difference. The force stencil is cubic, so Richardson cancels the O(d²)
    central-difference correction.
    """
    def force(b):
        mid = .5*(left+b)
        diff = b-left
        return (CBASE+LAM*abs(mid)**2)*diff - .5*LAM*mid*abs(diff)**2
    def trace_at(d):
        xx = ((force(right+d)-force(right-d))/(2*d)).real
        yy = ((force(right+1j*d)-force(right-1j*d))/(2*d)).imag
        return .5*(xx+yy)
    return (4*trace_at(delta)-trace_at(2*delta))/3


def data_prediction(k2, radius):
    q = K1 - k2
    c = CBASE + LAM * radius**2
    d = c * kappa2(q)
    h = np.sqrt(NU**2 + d)
    pump = NU + np.sqrt(NU**2 + c*kappa2(K1))
    forcing = -LAM * radius * kappa2(K1)
    factors = np.cos(.5*A*(K1+k2))
    edge_dc = LAM * (factors + 2*radius*np.cos(.5*A*q)*forcing/d)
    return q, h, pump, forcing/d, edge_dc


def simulate(k2,radius,epsilon,rtol=1e-9,one_wave=False):
    q,h,pump,dc,edge_dc = data_prediction(k2,radius)
    qphase = q[0]*X + q[1]*Y
    pattern = (wave(K1)+wave(k2))/np.sqrt(2)
    if one_wave:
        pattern=wave(K1)
    phase = (1j**np.arange(4))[:,None,None]
    disturbance = epsilon * phase * pattern
    w = radius + disturbance
    v = -1j*pump*disturbance
    shape = w.shape
    initial = np.stack([w,v]).ravel()

    def rhs(t,values):
        total,vel = values.reshape(2,*shape)
        return np.stack([vel,edge_force(total)-2j*NU*vel]).ravel()
    # 1.75 slow periods resolves the DC level and both response poles.
    times = np.linspace(0,1.75*2*np.pi/(h-NU),161)
    sol = solve_ivp(rhs,(0,times[-1]),initial,method="DOP853",t_eval=times,
                    rtol=rtol,atol=rtol*.02)
    if not sol.success:
        raise RuntimeError(sol.message)
    design = np.stack([np.ones(len(times)),np.cos((h-NU)*times),np.cos((h+NU)*times)],axis=1)
    measured = np.empty((len(times),3))
    stencil_error = 0.
    energies = []
    for i,state in enumerate(sol.y.T):
        wt,vt = state.reshape(2,*shape)
        energies.append(force_energy(wt,vt))
        # The cosine coefficient is twice the mean, since q is not DC or Nyquist.
        measured[i,0] = 2*np.mean((wt.real-radius)*np.cos(qphase))/epsilon**2
        for d,axis in enumerate((-2,-1)):
            other = np.roll(wt,-1,axis=axis)
            response = probe_trace(wt,other)
            independent = CBASE+LAM*np.real(wt.conj()*other)
            stencil_error = max(stencil_error,float(np.max(abs(response-independent))))
            measured[i,d+1] = 2*np.mean((response-(CBASE+LAM*radius**2))
                                   * np.cos(qphase+.5*A*q[d]))/epsilon**2
    coeff = np.linalg.lstsq(design,measured,rcond=None)[0]
    factor = 1-.5*(1+NU/h)*design[:,1]-.5*(1-NU/h)*design[:,2]
    expected = dc*factor
    if one_wave:
        expected=np.zeros_like(expected)
        dc,edge_dc=0.,np.zeros(2)
    energies = np.array(energies)
    summary=dict(k2=k2.tolist(),q=q.tolist(),kappa_q_squared=kappa2(q),kappa_p_squared=kappa2(K1),
            radius=float(radius),epsilon=epsilon,rtol=rtol,one_wave=one_wave,pump_frequency=pump,
            pole_frequencies=[h-NU,h+NU],predicted_dc_radial=dc,fitted_dc_radial=coeff[0,0],
            predicted_dc_edges=edge_dc.tolist(),fitted_dc_edges=coeff[0,1:].tolist(),
            max_probe_stencil_identity_error=stencil_error,
            maximum_radial_trace_error=float(np.max(abs(measured[:,0]-expected))),
            maximum_relative_energy_drift=float(np.max(abs(energies/energies[0]-1))))
    return summary,np.column_stack([times,measured,expected])


def main():
    results = {}
    records = []
    def run(tag,k2,radius,eps,**options):
        info,series=simulate(np.asarray(k2),radius,eps,**options)
        results[tag]=info
        records.extend([[tag,*row] for row in series])
        return info,series
    partners = [[2,3],[3,-2],[-2,3],[-3,2],[-3,-2]]
    for i,k2 in enumerate(partners):
        run(f"orientation_{i}",k2,1.,.015)
    q=K1-np.array(partners[1])
    direct=np.cos(A*K1[0])
    null_radius=np.sqrt(CBASE*direct*kappa2(q)/(LAM*(2*kappa2(K1)-direct*kappa2(q))))
    cases=[]
    for i,scale in enumerate((.7,1.,1.3)):
        cases.append(run(f"null_radius_{i}",partners[1],scale*null_radius,.015))
    for eps in (.06,.03,.0075):
        run(f"amplitude_{eps}",partners[1],null_radius,eps)
    run("tolerance",partners[1],null_radius,.015,rtol=2e-11)
    run("single_wave",partners[1],null_radius,.015,one_wave=True)
    (ROOT/"data").mkdir(exist_ok=True)
    (ROOT/"figures").mkdir(exist_ok=True)
    (ROOT/"data/interference.json").write_text(json.dumps(results,indent=2)+"\n")
    with (ROOT/"data/interference.csv").open("w",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["case","time","radial_cosine_per_eps2","x_probe_cosine_per_eps2","y_probe_cosine_per_eps2","predicted_radial_trace"])
        writer.writerows(records)
    fig,axes=plt.subplots(1,2,figsize=(9,3.65),layout="constrained")
    ax=axes[0]
    chosen=[results[f"orientation_{i}"] for i in range(len(partners))]
    inverse=np.array([1/r['kappa_q_squared'] for r in chosen])
    responses=np.array([-r['fitted_dc_radial'] for r in chosen])
    line=np.linspace(0,max(inverse)*1.03)
    ax.plot(line,line*LAM*1.*kappa2(K1)/2,color=BLUE,label='Poisson prediction')
    ax.scatter(inverse,responses,facecolor='white',edgecolor=TEAL,s=43,zorder=3,label='Full lattice')
    ax.set(xlabel=r'Inverse fringe wave number  $1/\kappa_q^2$',ylabel=r'Static radial depression  $-x^{(2)}_q$',
           title='A   The source chooses the spatial scale')
    ax.legend(frameon=False,fontsize=8)
    ax=axes[1]
    radius=np.linspace(.65*null_radius,1.35*null_radius)
    expected=[data_prediction(np.asarray(partners[1]),r)[4][0] for r in radius]
    ax.plot(radius,expected,color=BLUE,label='Net edge response')
    ax.axhline(direct,color=TEAL,ls='--',lw=1.25,label='Direct interference')
    ax.axhline(0,color='.5',lw=.8)
    ax.scatter([v[0]['radius'] for v in cases],[v[0]['fitted_dc_edges'][0] for v in cases],
               facecolor='white',edgecolor=RED,s=43,zorder=3,label='Full lattice')
    ax.set(title='B   A visible fringe can give zero DC signal',xlabel='Circular carrier radius  R',
           ylabel=r'Static horizontal probe fringe / $\epsilon^2$')
    ax.legend(frameon=False,fontsize=7.8)
    for ax in axes:ax.grid(alpha=.16)
    fig.savefig(ROOT/"figures/interference.png",dpi=240,bbox_inches="tight")
    plt.close(fig)
    fig, axes = plt.subplots(1,2,figsize=(9.0,3.5),layout="constrained")
    case,time_series=cases[1]
    t,x,px,py,pred = time_series.T
    ax=axes[0]
    ax.plot(t,px,color=BLUE,lw=1.8,label='Differential pulse readout')
    ax.plot(t,LAM*(direct+2*null_radius*pred),color=RED,ls='--',lw=1.05,label='Quadratic prediction')
    ax.axhline(0,ls=':',color='0.5',lw=.8)
    ax.set(title='A   A stationary null retains an oscillation',xlabel='Time',ylabel='Horizontal probe fringe / ε²')
    ax.legend(frameon=False,fontsize=8)
    ax=axes[1]
    scale=np.array([.06,.03,.015,.0075])
    fits=[abs(results[tag]['fitted_dc_edges'][0]) for tag in ('amplitude_0.06','amplitude_0.03','null_radius_1','amplitude_0.0075')]
    ax.loglog(scale,fits,'o-',color=TEAL,label='Measured residual')
    ax.loglog(scale,fits[-1]*(scale/scale[-1])**2,ls='--',color=RED,label='ε² reference')
    ax.set(title='B   Residual at the predicted zero',xlabel='Wave amplitude  ε',ylabel='Absolute DC fringe / ε²')
    ax.legend(frameon=False,fontsize=8)
    for ax in axes:ax.grid(alpha=.17)
    fig.savefig(ROOT/"figures/interference_trace.png",dpi=235,bbox_inches="tight")
    plt.close(fig)
    print(json.dumps({name: [d["predicted_dc_radial"],d["fitted_dc_radial"],
              d["predicted_dc_edges"][0],d["fitted_dc_edges"][0],
              d["maximum_radial_trace_error"],d["maximum_relative_energy_drift"]] for name,d in results.items()},indent=2))
    assert max(r["maximum_relative_energy_drift"] for r in results.values())<3e-7
    assert abs(results["single_wave"]["fitted_dc_edges"][0])<1e-7
    assert abs(results["amplitude_0.0075"]["fitted_dc_edges"][0])<.008
    assert all(np.sign(d["predicted_dc_edges"][0])==np.sign(d["fitted_dc_edges"][0])
               for d in (cases[0][0],cases[2][0]))

if __name__=="__main__":
    main()
