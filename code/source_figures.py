"""Render the mode projections and finite-ring calibration from the numerical study."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

from source_return import AXIS, N, S, T0, evolve, exact_state

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
DATA = ROOT / "data"
BLUE, GOLD, INK, GRAY = "#007697", "#b6532a", "#172d40", "#5c6970"
PALE = "#91c7ce"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.4,
                     "axes.titlesize": 10.0, "axes.titleweight": "semibold",
                     "axes.titlelocation": "left", "axes.titlepad": 7,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#89949a", "axes.labelcolor": INK,
                     "axes.linewidth": .65, "xtick.color": GRAY, "ytick.color": GRAY,
                     "text.color": INK, "legend.frameon": False, "savefig.facecolor": "white"})


def read_numbers(name):
    with (DATA / name).open(newline="") as source:
        return [{key: float(value) for key, value in row.items()}
                for row in csv.DictReader(source)]


def modes():
    fig, axes = plt.subplots(1, 3, figsize=(9.05, 3.15),
                             gridspec_kw={"width_ratios": [1,1,1.1]}, layout="constrained")
    phase = np.linspace(0, T0, 11001)
    ref = exact_state(phase)[2]
    balanced = np.exp(.45j*phase) + np.exp(-2j*phase)
    beat = 2*np.pi/float(S)
    names = ["a   Reference launch", "b   Equal mode amplitudes"]
    for ax, path, title in zip(axes, [ref, balanced], names):
        ax.plot(path.real,path.imag, color=PALE, lw=.57)
        segment = path[phase <= beat]
        ax.plot(segment.real,segment.imag,color=BLUE, lw=1.9)
        ax.scatter(path[0].real, path[0].imag, s=24, fc=GOLD, ec="white", lw=.5, zorder=4)
        ax.set(xlim=(-2.15,2.15), ylim=(-2.15,2.15), xlabel="Position  x", ylabel="Position  y",
               xticks=[-2,0,2],yticks=[-2,0,2], aspect="equal")
        ax.set_title(title)
    t = np.linspace(0, 2*beat, 701)
    u = exact_state(t)[2]
    w = np.exp(.45j*t) + np.exp(-2j*t)
    ax=axes[2]
    ax.plot(t/beat, abs(u)**2, color=BLUE, lw=2.1, label="Reference")
    ax.plot(t/beat, abs(w)**2, color=GOLD, ls="--", lw=1.9, label="Equal amplitudes")
    ax.set(xlim=(0,2), ylim=(-.12,4.25), yticks=[0,1,2,3,4], xlabel="Time / beat period",
           ylabel=r"Squared radius  $|z|^2$")
    ax.set_title("c   The radial beat")
    ax.grid(axis="y",alpha=.16)
    ax.legend(loc="lower center",bbox_to_anchor=(.5,.13),fontsize=7.5,
              frameon=True,facecolor="white",edgecolor="none",framealpha=.94)
    fig.savefig(FIG / "source_modes.png",dpi=240,bbox_inches="tight",pad_inches=.07)
    plt.close(fig)


def ring():
    summary=json.loads((DATA / "source_results.json").read_text())
    scanned=read_numbers("source_radius_scan.csv")
    angles=read_numbers("source_axis_scan.csv")
    w=summary["tuned_omega"]
    fig, axes=plt.subplots(1,3,figsize=(9.05,3.15),layout="constrained")
    ax=axes[0]
    half_time=summary["tuned_period"]/(2*N)
    arc=evolve(20,w,half_time,tol=1e-13)
    pos=arc.y[0]+1j*arc.y[1]
    second=np.exp(2j*AXIS)*pos[::-1].conj()
    for angle in [0,AXIS,2*AXIS]:
        ax.plot([0,2.05*np.cos(angle)],[0,2.05*np.sin(angle)],color="#adbbc1",lw=.8,ls=":")
    ax.plot(pos.real,pos.imag,color=BLUE,lw=2.8)
    ax.plot(second.real,second.imag,color=GOLD,lw=2.8)
    ax.scatter([pos[0].real,pos[-1].real,second[-1].real],
               [pos[0].imag,pos[-1].imag,second[-1].imag],
               s=19,fc="white",ec=INK,zorder=4)
    ax.annotate("turning point",xy=(pos[-1].real,pos[-1].imag),xytext=(-6,-9),
                textcoords="offset points",ha="right",color=GRAY,fontsize=7.5)
    ax.text(.28,.04,r"$9\pi/49$",fontsize=8, color=GRAY)
    ax.set(xlim=(-.06,2.1),ylim=(-.06,2.01),xticks=[0,1,2],yticks=[0,1,2],
           xlabel="Position  x",ylabel="Position  y",aspect="equal")
    ax.set_title("a   Reflected orbit segment")
    ax=axes[1]
    ax.axhline(0,lw=.8,ls=":",color=GRAY)
    ax.plot([1e3*(row["omega"]-1.55) for row in angles],
            [1e3*row["angular_error_rad"] for row in angles],color=BLUE,lw=2.1)
    ax.scatter((w-1.55)*1e3,0,s=28,fc=GOLD,ec="white",lw=.6,zorder=3)
    ax.set(xlabel=r"Coupling shift  $10^3(\Omega-1.55)$",ylabel="Turning-axis error  (mrad)")
    ax.set_title("b   Calibration at R = 20")
    ax.grid(axis="y",alpha=.15)
    ax=axes[2]
    radius=np.array([row["radius"] for row in scanned])
    scaled=np.array([row["scaled_shift"] for row in scanned])
    asym=summary["first_order_coefficient"]
    ax.plot(1/radius**2,scaled,color=BLUE,marker="o",mfc="white",ms=4.0,lw=1.7,label="Shooting")
    ax.axhline(asym,color=GOLD,ls="--",lw=1.35,label="Perturbation limit")
    ax.set(xlabel=r"Inverse squared radius  $1/R^2$",
           ylabel=r"Scaled shift  $R^2(\Omega_* - 1.55)$",xticks=[0,.005,.01])
    ax.yaxis.set_major_locator(MaxNLocator(4))
    ax.ticklabel_format(style="plain",axis="y",useOffset=False)
    ax.legend(loc="upper left",fontsize=7.4)
    ax.set_title("c   Radius dependence")
    ax.grid(axis="y",alpha=.15)
    fig.savefig(FIG / "source_ring.png",dpi=240,bbox_inches="tight",pad_inches=.07)
    plt.close(fig)


if __name__ == "__main__":
    FIG.mkdir(exist_ok=True)
    modes()
    ring()
