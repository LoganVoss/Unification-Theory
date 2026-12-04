"""Shot-level, retrospective robustness analysis of four Zenodo 7686404 scans."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
REFERENCE = json.loads((ROOT / "benchmark/summary.json").read_text())
HBAR, MASS, PIXEL = 1.054571726e-34, 1.443160e-25, 1.9465e-6
SEED = 384350
RESAMPLES = 10000


def load_scan(scan, folder):
    name = f"phase_and_mean_density_scan_{scan}.mat"
    path = folder / name
    if not path.exists():
        with urlopen(f"https://zenodo.org/records/7686404/files/{name}?download=1", timeout=120) as r:
            path.write_bytes(r.read())
    if hashlib.md5(path.read_bytes()).hexdigest() != REFERENCE["scans"][scan]["raw_md5"]:
        raise ValueError(f"Archive checksum mismatch for {name}")
    return loadmat(path, squeeze_me=True)


def pair_weights(grid, radius, shift, scale):
    midpoint = (grid[:, None] + grid[None, :]) / 2
    separation = grid[None, :] - grid[:, None]
    mid = abs(midpoint) <= radius
    def band(lo, hi):
        chosen = mid & (separation >= (lo + shift) * scale) & (separation < (hi + shift) * scale)
        if not chosen.any():
            raise ValueError("Empty separation band")
        return chosen / chosen.sum()
    return band(7, 14) - band(22, 34)


def scores(velocity, weights):
    return np.einsum("si,ij,sj->s", velocity, weights, velocity, optimize=True)


def bootstrap_delta(early, base, rng):
    def ensemble(sample):
        return sample[rng.integers(len(sample), size=(RESAMPLES, len(sample)))].mean(axis=1)
    return ensemble(early) - ensemble(base)


def analyze(folder, out):
    rng = np.random.default_rng(SEED)
    profiles, counts, scans, sensitivity, series, draws = 0, 0, {}, [], [], {}
    for scan, ref in REFERENCE["scans"].items():
        raw = load_scan(scan, folder)
        grid = raw["z_grid_phase_si"][1:] * 1e6
        weights = pair_weights(grid, 8, 0, 1)
        times = np.asarray(raw["times_si"]) * 1e3
        early = ref["early_time_ms"]
        select = {}
        for time, phase in zip(times, raw["phase"]):
            velocity = np.diff(phase, axis=1) * HBAR / (MASS * PIXEL) / 1e-4
            products = scores(velocity, weights)
            centered = velocity - velocity.mean(axis=0)
            corrected = scores(centered, weights).sum() / (len(velocity)-1)
            series.append([scan, float(time), len(velocity), products.mean(), corrected])
            profiles += len(velocity)
            counts += 1
            for mark in (0, early):
                if np.isclose(time, mark):
                    select[mark] = (velocity, products, corrected)
        before, after = select[0], select[early]
        delta = float(after[1].mean() - before[1].mean())
        np.testing.assert_allclose(delta, ref["delta_D"], atol=1e-12)
        draws[scan] = bootstrap_delta(after[1], before[1], rng)
        variants = []
        for radius in (6, 8, 10):
            for shift in (-PIXEL*1e6, 0, PIXEL*1e6):
                for scale in (0.95, 1., 1.05):
                    w = pair_weights(grid, radius, shift, scale)
                    effect = scores(after[0], w).mean() - scores(before[0], w).mean()
                    variants.append(effect)
                    sensitivity.append([scan, radius, shift, scale, effect])
        scans[scan] = dict(condition=ref["condition"], early_ms=early, n0=len(before[1]),
                           n1=len(after[1]), delta=delta, bootstrap95=np.quantile(draws[scan],[.025,.975]).tolist(),
                           centered_delta=float(after[2]-before[2]), min_variant=min(variants),
                           max_variant=max(variants), positive_variants=int(np.sum(np.array(variants)>0)))
    pair = ("10419","9185")
    contrast = draws[pair[0]] - draws[pair[1]]
    result = dict(source_doi="10.5281/zenodo.7686404", bootstrap_replications=RESAMPLES, seed=SEED,
                  profiles=profiles, frames=counts, scans=scans,
                  sharp_minus_primary_homogeneous=dict(delta=scans[pair[0]]["delta"]-scans[pair[1]]["delta"],
                                                       bootstrap95=np.quantile(contrast,[.025,.975]).tolist()))
    for file, header, rows in [("time_series.csv",["scan","time_ms","shots","D","D_centered_unbiased"],series),
                               ("window_sensitivity.csv",["scan","midpoint_radius_um","common_shift_um","band_scale","delta_D"],sensitivity)]:
        with (out/file).open("w",newline="") as f:
            writer=csv.writer(f)
            writer.writerow(header)
            writer.writerows(rows)
    (out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    return result, series


def plot(result, series, out):
    fig, (left,right) = plt.subplots(1,2,figsize=(9,3.45),layout="constrained",
                                    gridspec_kw={"width_ratios":[1.35,1]})
    colors = ["#006b78","#b55222","#705099","#397238"]
    for i,(key,run) in enumerate(result["scans"].items()):
        t = np.array([row[1:] for row in series if row[0]==key])
        label = f"{key}  " + ["homogeneous","sharp","smooth","homogeneous II"][i]
        left.plot(t[:,0],t[:,2],".-",label=label,ms=4,lw=1.3,color=colors[i])
        lo, hi=run["bootstrap95"]
        right.plot([run["min_variant"],run["max_variant"]],[i-.12,i-.12],color="#a5b9c1",lw=3,
                   label="27 window choices" if i==0 else None)
        right.errorbar(run["delta"],i,xerr=[[run["delta"]-lo],[hi-run["delta"]]],fmt="o",
                       color=colors[i],capsize=3,label="95% shot bootstrap" if i==0 else None)
    left.set(xlabel="Time after quench (ms)",ylabel=r"Band contrast $D$ ($10^{-8}$ m$^2$/s$^2$)")
    left.legend(fontsize=7,frameon=False,ncol=2)
    right.set(yticks=range(4),yticklabels=result["scans"].keys(),xlabel=r"Early change $\Delta D$ (same units)")
    right.set_ylim(3.45,-.6)
    right.legend(fontsize=7,frameon=False,loc="upper left",bbox_to_anchor=(0,-.16),ncol=2)
    left.axhline(0,color="gray",lw=.6); right.axvline(0,color="gray",lw=.6)
    for ax in (left,right):
        ax.spines[["top","right"]].set_visible(False)
    fig.savefig(out/"front_contrast.png",dpi=190,bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir",type=Path,required=True,help="Cache for public Zenodo .mat files")
    parser.add_argument("--out",type=Path,default=HERE)
    args=parser.parse_args()
    args.raw_dir.mkdir(parents=True,exist_ok=True)
    args.out.mkdir(parents=True,exist_ok=True)
    data, rows=analyze(args.raw_dir,args.out)
    plot(data,rows,args.out)
    print(json.dumps(data,indent=2))
