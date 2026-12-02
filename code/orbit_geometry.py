"""Signed curvature and winding of the calibrated counter-rotating orbit.

Read the exact reference parameters, compare the curvature to a position-only
stencil, and generate the figure and the data table. No experimental inputs.
"""
import csv
import json
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BLUE, AMBER, INK, GRAY = "#007697", "#b6532a", "#172d40", "#64737e"


def winding(curve):
    """Winding from incremental chord angles, including the closing chord."""
    return float(np.angle(np.roll(curve, -1) / curve).sum() / (2 * np.pi))


def curvature_stencil(position, h):
    """Fourth-order centered derivatives on a periodic uniform grid."""
    m2, m1, p1, p2 = (np.roll(position, i) for i in (2, 1, -1, -2))
    velocity = (m2 - 8*m1 + 8*p1 - p2) / (12*h)
    acceleration = (-m2 + 16*m1 - 30*position + 16*p1 - p2) / (12*h*h)
    return (velocity.conj()*acceleration).imag / abs(velocity)**3


def curve(t, A, B, u, v):
    slow, fast = A*np.exp(1j*u*t), B*np.exp(-1j*v*t)
    pos = slow + fast
    vel = 1j*(u*slow - v*fast)
    acc = -u*u*slow - v*v*fast
    return pos, vel, (vel.conj()*acc).imag / abs(vel)**3


def main():
    reference = json.loads((ROOT / "sources/source_parameters.json").read_text())["reference"]
    aq, bq = map(Fraction, reference["amplitudes"])
    uq, neg_vq = map(Fraction, reference["signed_frequencies"])
    vq = abs(neg_vq)
    A, B, u, v = map(float, (aq, bq, uq, vq))
    q = uq / vq
    rho = abs(bq / aq)
    beat = 2*np.pi/(u+v)
    cycles = (uq+vq)/Fraction(1,20)
    total = float(cycles)*beat
    constant = u**3*A*A - v**3*B*B
    # A and B are real and signed, which retains the source phase convention.
    modulation = u*v*(v-u)*A*B
    root_phase = np.arccos(-constant/modulation)/(2*np.pi)
    phase_roots = np.sort([root_phase, 1-root_phase])
    errors = []
    for samples_per_beat in (32, 64, 128):
        n = int(cycles)*samples_per_beat
        h = total/n
        t = np.arange(n)*h
        z, vel, kappa = curve(t, A, B, u, v)
        numerical = curvature_stencil(z, h)
        n_flips = np.count_nonzero(numerical*np.roll(numerical, -1)<0)
        errors.append(dict(samples_per_beat=samples_per_beat, sample_count=n,
                           curvature_max_abs_error=float(max(abs(numerical-kappa))),
                           inflections_by_stencil=int(n_flips),
                           position_winding=winding(z), tangent_winding=winding(vel)))
        assert n_flips == 98
    winding_controls = []
    for ratio in (0.025, 0.1, 0.4, 1.4):
        z, vel, k = curve(t, 1, ratio, u, v)
        winding_controls.append(dict(amplitude_ratio=ratio, position_winding=winding(z),
                                     tangent_winding=winding(vel),
                                     curvature_sign_changes=int(np.count_nonzero(k*np.roll(k,-1)<0))))
        assert round(winding(z)) == (9 if ratio<1 else -40)
        assert round(winding(vel)) == (9 if ratio<float(q) else -40)
    assert 0 < q*q < rho < q < 1
    phases = np.linspace(0, 1, 1001)
    pos, _, k = curve(phases*beat, A, B, u, v)
    nodes = curve(phase_roots*beat, A, B, u, v)[0]
    result = dict(source_amplitude_ratio=str(rho), speed_ratio=str(q), inflection_threshold=str(q*q),
                  beats_per_return=int(cycles), reference_inflections_exact=int(2*cycles),
                  beat_phase_of_inflections=phase_roots.tolist(),turning_number=9,
                  convergence=errors,controls=winding_controls)
    data = ROOT / "data"
    data.mkdir(exist_ok=True)
    (data / "orbit_geometry.json").write_text(json.dumps(result,indent=2)+'\n')
    with (data / "orbit_geometry.csv").open("w", newline="") as file:
        writer=csv.writer(file)
        writer.writerow(["beat_fraction","x","y","signed_curvature"])
        writer.writerows(zip(phases,pos.real,pos.imag,k))
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(8.3,3.3),gridspec_kw={"width_ratios":[1,1.55]})
    fig.subplots_adjust(left=.08,right=.99,top=.88,bottom=.19,wspace=.39)
    points=np.column_stack((pos.real,pos.imag))
    segs=np.stack((points[:-1], points[1:]),axis=1)
    ax.add_collection(LineCollection(segs,colors=np.where(k[:-1]>=0,BLUE,AMBER),linewidth=2.8))
    ax.scatter(nodes.real,nodes.imag,s=32,facecolor="white",edgecolor=INK,zorder=3)
    ax.autoscale()
    ax.set_aspect("equal", adjustable="box")
    ax.set(xlabel="x",ylabel="y",title="A   One beat of the orbit")
    ax.text(pos[0].real-.05,pos[0].imag+.025,"start",ha="right",color=GRAY,fontsize=8)
    bx.axhline(0,color=GRAY,ls="--",lw=.8)
    bx.fill_between(phases,0,k,where=k>=0,color=BLUE,alpha=.12)
    bx.fill_between(phases,0,k,where=k<=0,color=AMBER,alpha=.14)
    bx.plot(phases,k,color=INK,lw=1.8)
    bx.scatter(phase_roots,[0,0],s=32,facecolor="white",edgecolor=INK,zorder=3)
    bx.set(xlim=(0,1),xlabel="Fraction of a beat",ylabel="Signed path curvature",title="B   Reversal of bending direction")
    for axes in (ax,bx):
        axes.set_title(axes.get_title(),loc="left",fontsize=10.5,fontweight="bold",color=INK)
        axes.set_title("",loc="center")
        axes.spines[["top","right"]].set_visible(False)
        axes.spines[["bottom","left"]].set_color("#a7b3bb")
        axes.tick_params(colors=GRAY,labelsize=8,width=.5)
        axes.xaxis.label.set_color(INK)
        axes.yaxis.label.set_color(INK)
    figdir=ROOT/"figures"
    figdir.mkdir(exist_ok=True)
    fig.savefig(figdir/"orbit_geometry.png",dpi=260,facecolor="white",bbox_inches="tight",pad_inches=.10)
    plt.close(fig)


if __name__ == "__main__":
    main()
