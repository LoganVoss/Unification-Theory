"""Matched-energy initial-value experiments on the original square oscillator lattice.

Usage: python code/feedback_response.py. Output paths are relative to this study.
All fields are in the uniformly rotating internal frame and units are dimensionless.
"""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIGURES = ROOT / "figures"
LENGTH = 12.0
RADIUS = 2.0
NU = 49.0 / 40.0
C0SQ = 1.0
LAMBDA = 1.0
PHASE_AMPLITUDE = 0.8
BUMP_RADIUS = 2.0
CSTAR = C0SQ + LAMBDA * RADIUS**2


def metric_balance(field, velocity, force, spacing):
    """Check the exact local metric balance and its independently summed virial."""
    c = stiffness(field)
    geom_accel = 2*LAMBDA * (np.abs(velocity)**2 + (field.conj()*force).real)
    half_lap_c2 = np.zeros_like(c)
    strain = np.zeros_like(c)
    v2 = np.zeros(c.shape[:-2])
    v4 = np.zeros_like(v2)
    for axis in (-2, -1):
        other = np.roll(field,-1,axis=axis)
        jump2 = np.abs(other-field)**2
        midpoint2 = .25*np.abs(other+field)**2
        edge_stiffness = C0SQ + LAMBDA*midpoint2
        edge_source = LAMBDA*(3*edge_stiffness-C0SQ)*jump2/spacing**2
        strain += edge_source + np.roll(edge_source,1,axis=axis)
        flux = .5*(np.roll(c*c,-1,axis=axis)-c*c)/spacing**2
        half_lap_c2 += flux - np.roll(flux,1,axis=axis)
        v2 += np.sum(.5*C0SQ*jump2/spacing**2,axis=(-2,-1))
        v4 += np.sum(.5*LAMBDA*midpoint2*jump2/spacing**2,axis=(-2,-1))
    e = site_energy(field,velocity,spacing)
    geometric_side = geom_accel + 4*NU**2*(c-C0SQ)
    residual = geometric_side-half_lap_c2-4*LAMBDA*e+strain
    rhs_mean = LAMBDA*(4*e.sum(axis=(-2,-1))-8*v2-12*v4)/(c.shape[-1]*c.shape[-2])
    return float(np.max(np.abs(residual))), float(np.max(np.abs(
        geometric_side.mean(axis=(-2,-1)) - rhs_mean)))


def crest(grid):
    x, y = np.meshgrid(grid, grid, indexing="ij")
    theta = np.zeros_like(x)
    grad_x = np.zeros_like(x)
    grad_y = np.zeros_like(x)
    for center in (LENGTH / 4, 3 * LENGTH / 4):
        dx, dy = x-center, y-LENGTH/2
        p = np.maximum(1 - (dx*dx + dy*dy) / BUMP_RADIUS**2, 0)
        theta += PHASE_AMPLITUDE * p**6
        d = -12 * PHASE_AMPLITUDE * p**5 / BUMP_RADIUS**2
        grad_x += d * dx
        grad_y += d * dy
    return theta, grad_x**2 + grad_y**2


def edge_force(field, spacing):
    """Cartesian derivative of all forward edge potentials on a periodic array."""
    force = -NU**2 * field
    for axis in (-2, -1):
        other = np.roll(field, -1, axis=axis)
        delta = other-field
        mid = .5 * (other+field)
        stiffness = C0SQ + LAMBDA * np.abs(mid)**2
        pull = stiffness * delta / spacing**2
        common = -.5 * LAMBDA * mid * np.abs(delta)**2 / spacing**2
        force += pull + common + np.roll(-pull+common, 1, axis=axis)
    return force


def site_energy(field, velocity, spacing):
    """Half of each edge energy belongs to each endpoint."""
    energy = .5*(np.abs(velocity)**2 + NU**2*np.abs(field)**2)
    for axis in (-2, -1):
        other = np.roll(field, -1, axis=axis)
        mid = .5*(field+other)
        edge = .5*(C0SQ + LAMBDA*np.abs(mid)**2)*np.abs(other-field)**2 / spacing**2
        energy += .5*(edge + np.roll(edge, 1, axis=axis))
    return energy


def initial_state(n):
    spacing = LENGTH/n
    grid = np.arange(n)*spacing
    theta, grad2 = crest(grid)
    phase_speed2 = np.zeros_like(theta)
    gradient_source = np.zeros_like(theta)
    for axis in (0, 1):
        for shift in (-1, 1):
            delta = np.roll(theta, shift, axis=axis)-theta
            one_minus_cos = 2*np.sin(delta/2)**2
            midpoint_stiffness = C0SQ + LAMBDA*RADIUS**2*np.cos(delta/2)**2
            phase_speed2 += midpoint_stiffness * one_minus_cos / spacing**2
            gradient_source += (2*midpoint_stiffness-C0SQ)*one_minus_cos / spacing**2
    # Opposite identical velocity packets cancel global U(1) charge.
    signed_speed = np.sqrt(phase_speed2) * np.where(grid[:,None] < LENGTH/2, 1., -1.)
    unit = np.ones((n,n), complex)
    field = RADIUS * np.stack((unit, unit, np.exp(1j*theta)))
    velocity = np.zeros_like(field)
    velocity[1] = 1j*RADIUS*signed_speed
    sources = 2*LAMBDA*RADIUS**2*np.stack((phase_speed2, -gradient_source))
    continuum = 2*LAMBDA*RADIUS**2*grad2 * np.array([CSTAR, -(CSTAR+LAMBDA*RADIUS**2)])[:,None,None]
    return grid, field, velocity, sources, continuum


def stiffness(field):
    return C0SQ + LAMBDA*np.abs(field)**2


def refine_space():
    rows = []
    limit = (CSTAR+LAMBDA*RADIUS**2)/CSTAR
    for n in (24,48,96,192):
        grid, field, velocity, theory, continuum = initial_state(n)
        spacing = LENGTH/n
        acc = edge_force(field, spacing)
        c_tt = 2*LAMBDA*(np.abs(velocity)**2+(field.conj()*acc).real)
        model_response = c_tt[1:] - c_tt[0]
        site_error = np.max(np.abs(site_energy(field,velocity,spacing)[1]
                                    -site_energy(field,velocity,spacing)[2]))
        charges = np.imag(field.conj()*velocity).sum(axis=(1,2))*spacing**2
        # Integrated signed acceleration ratio avoids divisions at unexcited sites.
        ratio = -theory[1].sum()/theory[0].sum()
        point = (7*n//24, n//2)
        k, g = [float(2*c_tt[(i,)+point]/CSTAR**3) for i in (1,2)]
        error = np.linalg.norm(theory-continuum)/np.linalg.norm(continuum)
        rows.append(dict(n=n,a=spacing,positive_ratio=ratio,
                         ratio_error=abs(limit-ratio),relative_spatial_l2_error=error,
                         site_energy_max_difference=site_error,
                         total_charge_max_abs=float(np.max(np.abs(charges))),
                         analytic_vs_direct_accel_max_difference=float(np.max(np.abs(theory-model_response))),
                         Ricci_kinetic_at_point=k,Ricci_gradient_at_point=g))
    return rows


def trajectory(n, stop, dt, save_every):
    grid, f, v, sources, _ = initial_state(n)
    spacing = LENGTH/n
    baseline_energy = site_energy(f,v,spacing).sum(axis=(1,2))
    acc = edge_force(f,spacing)
    saved = []
    peak_drift = 0.
    balance = np.zeros(2)
    nsteps = int(round(stop/dt))
    assert np.isclose(stop,dt*nsteps)
    for step in range(nsteps+1):
        if step % save_every == 0:
            c=stiffness(f)
            saved.append(c)
            if step % (8*save_every) == 0:
                balance = np.maximum(balance,metric_balance(f,v,acc,spacing))
            rel=site_energy(f,v,spacing).sum(axis=(1,2))/baseline_energy-1
            peak_drift=max(peak_drift,float(np.max(np.abs(rel))))
        if step < nsteps:
            v += .5*dt*acc
            f += dt*v
            acc = edge_force(f,spacing)
            v += .5*dt*acc
    return np.arange(0,nsteps+1,save_every)*dt, np.asarray(saved), peak_drift, balance


def velocity_readout(times, curves, h):
    def at(t):
        index=np.flatnonzero(np.isclose(times,t,rtol=0,atol=1e-13)).item()
        return curves[index]
    # C_i(t) is even at both preparations: G by time reversal, K by conjugated
    # time reversal. Apply the centered fourth-order time readout to raw C.
    return (-2*at(2*h)+32*at(h)-30*at(0))/(12*h*h)


def independent_short_evolution():
    n = 24
    grid, f0, v0, _, _ = initial_state(n)
    shape=f0.shape
    def rhs(_, state):
        fields, speeds=state.reshape(2,*shape)
        return np.stack((speeds,edge_force(fields,LENGTH/n))).ravel()
    initial=np.stack((f0,v0)).ravel()
    endpoint=.06
    sol=solve_ivp(rhs,(0.,endpoint),initial,t_eval=[endpoint],method="DOP853",
                  rtol=2e-11,atol=2e-13)
    if not sol.success:
        raise RuntimeError(sol.message)
    ode=stiffness(sol.y[:,-1].reshape(2,*shape)[0])
    _,verlet,_,_=trajectory(n,endpoint,.0005,120)
    return float(np.max(abs(verlet[-1]-ode)))


def write_csv(name,rows):
    with (DATA/name).open("w",newline="") as f:
        writer=csv.DictWriter(f,rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def make_figure(grid, common_energy, times, response, curvature, point):
    marker_t=.15
    m=int(np.flatnonzero(np.isclose(times,marker_t)).item())
    positions = [common_energy, response[m,0], response[m,1]]
    fig,ax=plt.subplots(2,2,figsize=(8.4,5.55),layout="constrained")
    titles=("A    Matched excess energy", "B    Metric change from velocity",
            "C    Metric change from phase gradients")
    bound = max(1e-10,float(np.max(np.abs(response[m]))))
    for index,(panel,array,title) in enumerate(zip(ax.flat,positions,titles)):
        extent=(-LENGTH/(2*len(grid)), LENGTH-LENGTH/(2*len(grid)))*2
        cmap,lo,hi=("viridis",0,common_energy.max()) if index==0 else ("RdBu_r",-bound,bound)
        im=panel.imshow(array.T,origin="lower",extent=extent,cmap=cmap,vmin=lo,vmax=hi,
                        interpolation="nearest",aspect="equal")
        panel.plot(grid[point[0]],grid[point[1]],marker="+",ms=7,mew=1.3,c="white" if index==0 else "black")
        panel.set(xlabel="x",ylabel="y",xticks=(0,3,6,9,12),yticks=(0,3,6,9,12))
        fig.colorbar(im,ax=panel,pad=.02,shrink=.91,label=("Excess site energy" if index==0 else "ΔC at t = 0.15"))
        panel.set_title(title,fontsize=10,loc="left")
    panel=ax[1,1]
    colors=("#106d99","#bd583a")
    for j,label in enumerate(("Velocity","Phase gradient")):
        sample=response[:,j,point[0],point[1]]
        panel.plot(times,sample,color=colors[j],lw=2,label=label)
        sel=times<=.11
        panel.plot(times[sel],.5*curvature[j,point[0],point[1]]*times[sel]**2,
                   color=colors[j],ls=":",lw=1.7)
    panel.axhline(0,color=".55",lw=.7)
    panel.grid(alpha=.15)
    panel.set(xlabel="Time",ylabel="ΔC at the marked site")
    panel.legend(frameon=False,fontsize=8)
    panel.set_title("D    Nonlinear response at one site",fontsize=10,loc="left")
    fig.savefig(FIGURES/"feedback_response.png",dpi=220)
    plt.close(fig)


def run():
    DATA.mkdir(parents=True,exist_ok=True)
    FIGURES.mkdir(parents=True,exist_ok=True)
    spatial=refine_space()
    write_csv("feedback_refinement.csv",spatial)
    n=72
    grid, field, velocity, sources, _=initial_state(n)
    init_energy=site_energy(field,velocity,LENGTH/n)
    times, curves, drift, balance=trajectory(n,.45,.000625,4)
    _, coarse, coarse_drift, _=trajectory(n,.45,.00125,2)
    response=curves[:,1:]-curves[:,:1]
    point=(7*n//24,n//2)
    trace=[dict(t=float(t),C_v=float(arr[1,point[0],point[1]]),
                C_g=float(arr[2,point[0],point[1]]),C_unloaded=float(arr[0,point[0],point[1]]))
           for t,arr in zip(times,curves)]
    write_csv("feedback_trace.csv",trace)
    measured=velocity_readout(times,curves,.01)
    inferred=measured[1:]-measured[0]
    readout_error=np.linalg.norm(inferred-sources)/np.linalg.norm(sources)
    spatial_orders=[np.log2(a['relative_spatial_l2_error']/b['relative_spatial_l2_error'])
                    for a,b in zip(spatial,spatial[1:])]
    idx=np.flatnonzero(np.isclose(times,.15)).item()
    np.savez_compressed(DATA/"feedback_fields.npz",grid=grid,t=.15,
                        initial_excess_energy=init_energy[1]-init_energy[0],
                        response_velocity=response[idx,0],response_phase=response[idx,1],
                        initial_metric_acceleration_velocity=sources[0],initial_metric_acceleration_phase=sources[1])
    make_figure(grid,init_energy[1]-init_energy[0],times,response,sources,point)
    summary=dict(parameters=dict(R=RADIUS,nu=NU,c0_squared=C0SQ,coupling=LAMBDA,side=LENGTH,
                                  phase_amplitude=PHASE_AMPLITUDE,bump_radius=BUMP_RADIUS),
                 dimensionless=True, probe_site=[float(grid[i]) for i in point],
                 predicted_signed_continuum_ratio=-(CSTAR+LAMBDA*RADIUS**2)/CSTAR,
                 spacings=spatial,observed_spatial_orders=spatial_orders,
                 time_test=dict(n=n,dt=.000625,coarse_dt=.00125,T=.45,
                                readout_h=.01,
                                max_pointwise_metric_equation_abs_residual=float(balance[0]),
                                max_spatial_mean_virial_abs_residual=float(balance[1]),relative_L2_measured_vs_predicted_acceleration=float(readout_error),
                                curvature_from_time_kinetic=float(2*measured[(1,)+point]/CSTAR**3),
                                curvature_from_time_phase=float(2*measured[(2,)+point]/CSTAR**3),
                                measured_signed_integrated_ratio=float(inferred[1].sum()/inferred[0].sum()),
                                max_abs_C_change_under_step_halving=float(abs(curves-coarse).max()),
                                fine_relative_energy_drift=drift,coarse_relative_energy_drift=coarse_drift,
                                independent_DOP853_vs_verlet_endpoint_C_max=independent_short_evolution(),
                                delta_C_t015_velocity=float(response[(idx,0)+point]),
                                delta_C_t015_phase=float(response[(idx,1)+point])))
    assert max(i['site_energy_max_difference'] for i in spatial)<2e-12
    assert max(i['total_charge_max_abs'] for i in spatial)<2e-12
    assert max(i['analytic_vs_direct_accel_max_difference'] for i in spatial)<1e-10
    assert max(balance)<1e-9
    assert spatial_orders[-1]>1.9 and readout_error<2e-4
    assert summary['time_test']['curvature_from_time_kinetic']>0>summary['time_test']['curvature_from_time_phase']
    (DATA/'feedback_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    run()
