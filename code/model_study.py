"""Generate the paper's graph-model simulations, numeric tables and figures.

Run from any directory: python code/model_study.py
Simulation dependencies: NumPy, SciPy. Rendering: Matplotlib.
Every quantity is dimensionless. No experimental observations are used.
"""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.special import mathieu_a, mathieu_b

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIG = ROOT / "figures"
DATA.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)
OMEGA, K = 31 / 20, 9 / 10
NU = np.sqrt(K + OMEGA**2 / 4)
PERIOD = np.pi / NU
C0_SQUARED, LAMBDA = 1.0, 1.0
REFERENCE = (90 / 49, -67 / 490)
BALANCED = (1.0, 1.0)
BLUE, GOLD, INK, GRAY = "#007697", "#b6532a", "#172d40", "#5c6970"


def coefficients(modes):
    """Mean and signed first harmonic of the edge stiffness on a uniform orbit."""
    a, b = modes
    return C0_SQUARED + LAMBDA * (a*a+b*b), 2*LAMBDA*a*b


def band_functions(s, h):
    q = -s*h/2
    return 1+s-mathieu_b(2, q), 1+s-mathieu_a(2, q)


def monodromy(s, h, tol=2e-12):
    """Independent time-domain Hill propagation over x in [0,pi]."""
    def rhs(x, values):
        m = values.reshape(2, 2)
        restoring = 1+s+s*h*np.cos(2*x)
        return np.array([m[1], -restoring*m[0]]).ravel()
    result = solve_ivp(rhs, (0, np.pi), np.eye(2).ravel(),
                       method="DOP853", rtol=tol, atol=tol/100)
    if not result.success:
        raise RuntimeError(result.message)
    return result.y[:, -1].reshape(2, 2)


def exponent_from_trace(trace):
    return NU/np.pi*np.arccosh(np.maximum(1., np.abs(trace)/2))


def curve_trace(s, h, n_steps):
    """Vectorized RK4 discriminant for visualization; DOP853 checks selected points."""
    y = np.repeat(np.eye(2)[:, :, None], len(s), axis=2)
    dx = np.pi/n_steps

    def rhs(x, v):
        return np.array([v[1], -(1+s+s*h*np.cos(2*x))*v[0]])

    for i in range(n_steps):
        x = i*dx
        k1 = rhs(x, y)
        k2 = rhs(x+dx/2, y+dx*k1/2)
        k3 = rhs(x+dx/2, y+dx*k2/2)
        k4 = rhs(x+dx, y+dx*k3)
        y += dx/6*(k1+2*k2+2*k3+k4)
    return y[0, 0]+y[1, 1]


def save_csv(path, header, columns):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(header)
        writer.writerows(zip(*columns))


def geometry(modes):
    mean, harmonic = coefficients(modes)
    time = np.linspace(0, 2*PERIOD, 1001)
    c = mean+harmonic*np.cos(2*NU*time)
    c_dot = -2*NU*harmonic*np.sin(2*NU*time)
    c_ddot = -4*NU**2*harmonic*np.cos(2*NU*time)
    # Two spatial dimensions, metric ds^2 = -C^2 dt^2 + C(dx^2 + dy^2).
    scalar_curvature = 2*c_ddot/c**3-2.5*c_dot**2/c**4
    tortoise = cumulative_trapezoid(np.sqrt(c), time, initial=0)
    amp_sum = np.sqrt((np.max(c)-C0_SQUARED)/LAMBDA)
    amp_diff = np.sqrt((np.min(c)-C0_SQUARED)/LAMBDA)
    reconstructed = sorted(((amp_sum+amp_diff)/2, (amp_sum-amp_diff)/2))
    return (time, c, scalar_curvature, tortoise), {
        "C_mean":mean, "C_harmonic":harmonic,
        "C_min":float(np.min(c)), "C_max":float(np.max(c)),
        "speed_min":float(np.sqrt(min(c))), "speed_max":float(np.sqrt(max(c))),
        "ricci_range_sampled":[float(min(scalar_curvature)),float(max(scalar_curvature))],
        "recovered_unordered_mode_magnitudes":reconstructed,
        "inverse_max_error":max(abs(np.array(reconstructed)-sorted(np.abs(modes)))),
    }


def find_band(modes):
    mean, harmonic = coefficients(modes)
    h = harmonic/mean
    # Characteristic values b2 and a2 bracket the even Mathieu gap.
    boundaries = [brentq(lambda s:band_functions(s,h)[i],1.5,5.8,
                        xtol=1e-13) for i in range(2)]

    def growth(s):
        return exponent_from_trace(np.trace(monodromy(s,h)))
    peak = minimize_scalar(lambda s:-growth(s),
                           bounds=tuple(boundaries), method="bounded",
                           options={"xatol":1e-11})
    center = peak.x
    matrix = monodromy(center,h)
    control = monodromy(center,0.0)
    # Compare edge positions from two independent algorithms.
    middle = sum(boundaries)/2
    edges_from_trace = [brentq(lambda s:np.trace(monodromy(s,h))-2, lo, hi)
                         for lo, hi in [(boundaries[0]-.04,middle),
                                       (middle,boundaries[1]+.04)]]
    s_plot = np.unique(np.r_[np.linspace(0,5.25,680),np.linspace(*boundaries,130),center])
    tr = curve_trace(s_plot,h,700)
    fine = curve_trace(s_plot,h,1400)
    control_tr = 2*np.cos(np.pi*np.sqrt(1+s_plot))
    return (s_plot, exponent_from_trace(fine),fine,control_tr), {
        "h":h,"s_edges":boundaries,"kappa_edges":list(NU*np.sqrt(np.array(boundaries)/mean)),
        "s_peak":center,"kappa_peak":NU*np.sqrt(center/mean),
        "peak_rate_per_t":growth(center), "peak_monodromy_trace":np.trace(matrix),
        "peak_monodromy_det_error":abs(np.linalg.det(matrix)-1),
        "peak_rate_refinement_abs":abs(growth(center)-exponent_from_trace(np.trace(monodromy(center,h,2e-13)))),
        "max_s_edge_discrepancy_spectral_vs_DOP853":float(max(abs(np.array(edges_from_trace)-boundaries))),
        "max_trace_change_RK4_double_steps":float(max(abs(fine-tr))),
        "circular_control_growth":exponent_from_trace(np.trace(control)),
        "circular_control_trace_error":abs(np.trace(control)-2*np.cos(np.pi*np.sqrt(1+center)))
    }


def stripe(band):
    """Exact alternating-row invariant subspace in co-rotating coordinates."""
    h = band["h"]
    s = band["s_peak"]
    q2 = band["kappa_peak"]**2
    spacing = 2/np.sqrt(q2)  # kappa for k_x a=pi, k_y=0
    seed = 0.01
    matrix = monodromy(s,h)
    vals, vecs = np.linalg.eig(matrix)
    direction = np.real(vecs[:,np.argmax(np.abs(vals))])
    # X and W stay real for a balanced carrier and this initial eigenvector.
    initial = [2.,0.,seed,seed*NU*direction[1]/direction[0]]
    time = np.linspace(0,34*PERIOD,3401)

    def solve(rhs,tol):
        result = solve_ivp(rhs,(time[0],time[-1]),initial,method="DOP853",
                           t_eval=time,rtol=tol,atol=tol/100)
        if not result.success:
            raise RuntimeError(result.message)
        return result.y

    def rhs(t,y):
        x,v,w,u = y
        return [v,-(NU**2+q2*LAMBDA*w*w)*x,
                u,-(NU**2+q2*(C0_SQUARED+LAMBDA*x*x))*w]

    x,v,w,u = solve(rhs,2e-12)
    fine = solve(rhs,4e-13)
    # Co-rotating conserved energy per graph site.
    carrier = (v*v+NU**2*x*x)/2
    probe = (u*u+(NU**2+q2*(C0_SQUARED+LAMBDA*x*x))*w*w)/2
    energy = carrier+probe
    # For these real co-rotating trajectories canonical angular momentum is zero;
    # the laboratory energy equals the co-rotating energy.
    x0 = 2*np.cos(NU*time)
    def one_way(t,y):
        return [y[1], -(NU**2+q2*(C0_SQUARED+4*LAMBDA*np.cos(NU*t)**2))*y[0]]
    one = solve_ivp(one_way,(time[0],time[-1]),initial[2:],t_eval=time,
                    method="DOP853",rtol=2e-12,atol=2e-14)
    if not one.success:
        raise RuntimeError(one.message)
    pred_w,pred_u=one.y
    pred_energy = (pred_u**2+(NU**2+q2*(C0_SQUARED+LAMBDA*x0*x0))*pred_w**2)/2
    source = q2*LAMBDA*x*v*w*w
    source_check = cumulative_trapezoid(source, time, initial=0)
    max_index = np.argmax(probe)
    # Independent test: forces from differentiating all positive-direction edges
    # of a finite 6x4 graph; compare with exact stripe equations on snapshots.
    force_error=0.
    sign = np.broadcast_to(((-1.)**np.arange(6))[:,None],(6,4))
    for j in np.linspace(0,len(time)-1,13,dtype=int):
        nodes=x[j]+sign*w[j]
        force=-NU**2*nodes
        for axis in (0,1):
            neighbor = np.roll(nodes,-1,axis=axis)
            mid = (nodes+neighbor)/2
            diff = neighbor-nodes
            stiffness = C0_SQUARED+LAMBDA*mid**2
            center_load = -LAMBDA*mid*diff**2/(2*spacing**2)
            plus = stiffness*diff/spacing**2
            force += (plus+center_load)+np.roll(-plus+center_load,1,axis=axis)
        az = rhs(time[j],(x[j],v[j],w[j],u[j]))
        force_error = max(force_error,np.max(abs(force-az[1]-sign*az[3])))
    return (time,x,w,carrier,probe,pred_energy,source), {
        "stripe_spacing":spacing,"kappa_squared":q2,"initial_X_V_W_U":initial,
        "normalized_duration_carrier_beats":34,
        "peak_probe_energy_fraction":probe[max_index]/energy[0],
        "peak_time_in_beats":time[max_index]/PERIOD,
        "initial_probe_energy_fraction":probe[0]/energy[0],
        "one_way_probe_fraction_at_final":pred_energy[-1]/energy[0],
        "max_relative_energy_drift":max(abs(energy-energy[0]))/energy[0],
        "max_state_discrepancy_tolerance_refinement":np.max(np.abs(fine-np.array([x,v,w,u]))),
        "max_full_lattice_force_discrepancy":force_error,
        "trapezoid_integrated_work_max_relative_residual":max(abs(probe-probe[0]-source_check))/energy[0]
    }


def style():
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":9.4,
        "axes.spines.top":False,"axes.spines.right":False,
        "axes.edgecolor":"#9eacb1","axes.labelcolor":INK,"text.color":INK,
        "xtick.color":GRAY,"ytick.color":GRAY,"legend.frameon":False,
        "axes.titleweight":"bold","axes.titlelocation":"left",
        "axes.titlesize":11,"legend.fontsize":8,"savefig.facecolor":"white"})


def geometry_plot(g):
    time,c,curvature,travel = g
    mean,_ = coefficients(REFERENCE)
    fig, ax = plt.subplots(1,3,figsize=(9.05,3.0),layout="constrained")
    x=time/PERIOD
    ax[0].plot(x,np.sqrt(c),color=BLUE,lw=2.2,label="Two modes")
    ax[0].axhline(np.sqrt(mean),color=GOLD,ls="--",lw=1.5,label="Single mode, equal mean")
    ax[0].set(xlabel="Time / carrier beat",ylabel="Ray speed  √C",xlim=(0,2))
    ax[0].legend(loc="upper right",fontsize=7.4)
    ax[0].set_ylim(np.sqrt(c.min())-.02,np.sqrt(c.max())+.09)
    ax[0].set_title("a   A beat changes propagation")
    ax[1].plot(x,curvature,color=BLUE,lw=2.2)
    ax[1].axhline(0,color=GOLD,ls="--",lw=1.5)
    ax[1].set(xlabel="Time / carrier beat",ylabel="Ricci scalar  R",xlim=(0,2))
    ax[1].set_title("b   Intrinsic curvature")
    # Characteristic wavefronts from several emission times. Horizontal offset
    # is travel distance minus the equal-mean ray displacement to resolve it.
    for emit in (0,125,250,375):
        t=time[emit:]
        displacement=travel[emit:]-travel[emit]-np.sqrt(mean)*(t-time[emit])
        ax[2].plot(t/PERIOD,displacement,lw=1.6,label=f"{time[emit]/PERIOD:g}")
    ax[2].axhline(0,color=GOLD,ls="--",lw=1.1)
    ax[2].set(xlabel="Time / carrier beat",ylabel="Ray offset from uniform control",xlim=(0,2))
    ax[2].set_title("c   Integrated ray displacement")
    ax[2].legend(title="Emission (beats)",fontsize=7,ncol=2,loc="lower left",
                 title_fontsize=7,columnspacing=.7,handlelength=1.4)
    for axis in ax:
        axis.grid(axis="y",alpha=.12)
    fig.savefig(FIG/"model_geometry.png",dpi=240,bbox_inches="tight")
    plt.close(fig)


def bands_plot(bands, simulations, energies):
    fig,ax=plt.subplots(1,3,figsize=(9.05,3.05),layout="constrained")
    for axis,name,color in zip(ax,("reference","balanced"),(BLUE,BLUE)):
        s,growth,_,_=simulations[name]
        start,end=bands[name]["s_edges"]
        margin=(end-start)*.3
        axis.plot(s,growth,color=color,lw=2.3)
        axis.set_xlim(start-margin,end+margin)
        axis.axhline(0,color=GOLD,ls="--",lw=1.1)
        for edge in (start,end):
            axis.axvline(edge,color=GRAY,alpha=.5,ls=":",lw=.8)
        axis.set(xlabel="Dimensionless dispersion  s",ylabel="Growth rate per unit time")
        axis.ticklabel_format(style="plain",useOffset=False)
    ax[0].set_title("a   Reference launch")
    ax[1].set_title("b   Equal mode amplitudes")
    t,_,_,carrier,probe,pred,_=energies
    total=carrier[0]+probe[0]
    ax[2].plot(t/PERIOD,pred/total,color=GRAY,ls=":",lw=1.3,label="Prescribed carrier")
    ax[2].plot(t/PERIOD,carrier/total,color=GOLD,lw=1.1,label="Carrier")
    ax[2].plot(t/PERIOD,probe/total,color=BLUE,lw=1.3,label="Stripe + coupling")
    ax[2].set(ylim=(-.03,1.08),xlim=(0,34),xlabel="Time / carrier beat",ylabel="Fraction of initial energy")
    ax[2].legend(loc="center left",fontsize=7.5)
    ax[2].set_title("c   Finite carrier energy")
    for axis in ax:
        axis.grid(axis="y",alpha=.12)
    fig.savefig(FIG/"model_bands.png",dpi=240,bbox_inches="tight")
    plt.close(fig)


def main():
    style()
    g,geometric_numbers=geometry(REFERENCE)
    single= (np.sqrt(sum(x*x for x in REFERENCE)),0.)
    gc,control=geometry(single)
    save_csv(DATA/"model_geometry.csv",["time","edge_stiffness","ricci_scalar",
             "right_ray_displacement_from_t0","equal_mean_single_stiffness"],
             (*g,gc[1]))
    bands,curves={},{}
    for name,modes in (("reference",REFERENCE),("balanced",BALANCED)):
        curves[name],bands[name]=find_band(modes)
        save_csv(DATA/f"model_band_{name}.csv",
                 ["s","growth_per_t","monodromy_trace","equal_mean_single_trace"],curves[name])
    energies,bench=stripe(bands["balanced"])
    save_csv(DATA/"model_stripe.csv",["time","carrier_X","stripe_W","carrier_energy",
             "stripe_plus_coupling_energy","prescribed_carrier_stripe_energy","power_to_stripe"],energies)
    report={"versions":{"numpy":np.__version__,"scipy":scipy.__version__,"matplotlib":matplotlib.__version__},
            "parameters":{"omega":OMEGA,"k":K,"nu":NU,"beat_period":PERIOD,
                          "c0_squared":C0_SQUARED,"lambda":LAMBDA,
                          "reference_modes":REFERENCE,"balanced_modes":BALANCED},
            "reference_geometry":geometric_numbers,"single_mode_geometry":control,
            "bands":bands,"reciprocal_stripe":bench}
    (DATA/"model_summary.json").write_text(json.dumps(report,indent=2)+"\n")
    geometry_plot(g)
    bands_plot(bands,curves,energies)
    assert geometric_numbers["inverse_max_error"]<1e-12
    assert np.max(abs(gc[2]))==0
    for b in bands.values():
        assert b["circular_control_growth"]==0 and b["max_s_edge_discrepancy_spectral_vs_DOP853"]<1e-6
        assert b["peak_monodromy_det_error"]<1e-9 and b["max_trace_change_RK4_double_steps"]<1e-7
    assert bench["max_relative_energy_drift"]<1e-9 and bench["max_full_lattice_force_discrepancy"]<1e-12
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    main()
