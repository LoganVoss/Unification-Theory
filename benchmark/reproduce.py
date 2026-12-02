"""Reconstruct measured velocity correlations from four Tajik et al. scans.

Usage: python benchmark/reproduce.py [--raw-dir DIRECTORY | --offline-plot]
Omitting the optional directory downloads the four CC BY 4.0 files to a temporary
directory. Existing files must be named phase_and_mean_density_scan_N.mat.
The deposited DOI is 10.5281/zenodo.7686404. This independent reprocessing
uses the pixel size, constants and uncentered second moment of the authors'
velocity_field_calculation.m. Publication DOI: 10.1073/pnas.2301287120.
"""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parent
RECORD = "https://zenodo.org/records/7686404"
SCANS = {
    9185: ("Homogeneous", "73febdec923b83c4c7fb8afc2014b467"),
    10419: ("Inhomogeneous, sharp edges", "4ed0479bfaebbad8781212fe88977e82"),
    8935: ("Inhomogeneous, smooth edges", "714d3eef8a32287b122806fead40584c"),
    10455: ("Homogeneous, supplementary", "16a6b44296b18019c3119ac0eff90d13"),
}
HBAR, MASS, PIXEL = 1.054571726e-34, 1.443160e-25, 1.9465e-6


def read_scan(scan, folder):
    filename = f"phase_and_mean_density_scan_{scan}.mat"
    path = folder / filename
    if not path.exists():
        with urlopen(f"{RECORD}/files/{filename}?download=1", timeout=90) as response:
            path.write_bytes(response.read())
    actual = hashlib.md5(path.read_bytes()).hexdigest()
    if actual != SCANS[scan][1]:
        raise ValueError(f"Zenodo checksum mismatch for {filename}")
    source = loadmat(path, squeeze_me=True)
    maps, shots, scores = [], [], {}
    grid = source["z_grid_phase_si"][1:]*1e6
    midpoint = (grid[:,None]+grid[None,:])/2
    separation = grid[None,:]-grid[:,None]
    def mask(low,high):
        return (abs(midpoint)<=8) & (separation>=low) & (separation<high)
    short, long = mask(7,14), mask(22,34)
    for t, phase in zip(source["times_si"], source["phase"]):
        velocity = (HBAR / MASS / PIXEL) * np.diff(phase, axis=1)
        maps.append(velocity.T @ velocity / len(phase))
        shots.append(len(phase))
        early = 6 if scan==8935 else 5
        if np.isclose(t*1e3, 0) or np.isclose(t*1e3,early):
            def per_shot(mask):
                left,right=np.where(mask)
                return (velocity[:,left]*velocity[:,right]).mean(axis=1)
            per_shot_difference=(per_shot(short)-per_shot(long))/1e-8
            # Independent paths via per-shot products and pooled matrix.
            matrix_difference=(maps[-1][short].mean()-maps[-1][long].mean())/1e-8
            np.testing.assert_allclose(per_shot_difference.mean(),matrix_difference,atol=1e-11)
            scores[int(round(t*1e3))]=per_shot_difference
        # A sample of cells checked against direct shot products.
        for a,b in ((2,9),(5,5)):
            np.testing.assert_allclose(maps[-1][a,b],np.mean(velocity[:,a]*velocity[:,b]),rtol=1e-12,atol=1e-20)
    return source["times_si"], source["z_grid_phase_si"][1:], np.stack(maps), shots, scores, int(short.sum()), int(long.sum())


def plot(arrays, figure):
    fig, axes = plt.subplots(2, 3, figsize=(8.2, 5.4))
    fig.subplots_adjust(left=.12, right=.86, bottom=.10, top=.93, wspace=.17, hspace=.43)
    for row, scan in enumerate((9185, 10419)):
        ts, grid, corr = [arrays[f"{key}_{scan}"] for key in ("time_s", "z_m", "C_m2_per_s2")]
        grid = grid*1e6
        spacing = grid[1]-grid[0]
        limits = (grid[0]-spacing/2, grid[-1]+spacing/2)
        for col, time in enumerate((0, 5, 10)):
            ax = axes[row, col]
            idx = np.flatnonzero(np.isclose(ts*1e3,time)).item()
            im = ax.imshow(corr[idx]/1e-8, origin="lower", extent=limits*2, vmin=-1, vmax=1,
                           interpolation="nearest", cmap="RdBu_r", aspect="equal")
            ax.set_title(f"{time} ms",fontsize=10,color="#172d40")
            if col==0:
                ax.set_ylabel("z′ (µm)")
            if row==1:
                ax.set_xlabel("z (µm)")
            ax.tick_params(length=2.5,labelsize=8)
        axes[row, 0].text(0,1.18,SCANS[scan][0],ha="left",va="bottom",fontsize=10,
                          transform=axes[row,0].transAxes,fontweight="bold",color="#172d40")
    bar = fig.colorbar(im,cax=fig.add_axes([.89,.17,.021,.64]),ticks=[-1,-.5,0,.5,1])
    bar.ax.set_ylabel("Velocity second moment (10⁻⁸ m² s⁻²)",size=9)
    bar.ax.tick_params(labelsize=8)
    fig.savefig(figure, dpi=220, bbox_inches="tight",pad_inches=.10)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--raw-dir",type=Path,help="reuse or populate this cache of Zenodo files")
    group.add_argument("--offline-plot",action="store_true",help="regenerate the figure from the bundled 59 matrices")
    args=parser.parse_args()
    if args.offline_plot:
        with np.load(ROOT/"correlations.npz") as archive:
            plot(archive,ROOT/"correlations.png")
        return
    summary={"source_doi":"10.5281/zenodo.7686404","data_license":"CC BY 4.0",
             "method":"Uncentered second moment of nearest-neighbor relative-phase gradient.",
             "scans":{}}
    arrays={}
    with TemporaryDirectory() as tmp:
        folder=args.raw_dir if args.raw_dir is not None else Path(tmp)
        folder.mkdir(parents=True,exist_ok=True)
        for scan,(label,checksum) in SCANS.items():
            times,grid,corr,shots,scores,nshort,nlong=read_scan(scan,folder)
            later=max(scores)
            before,after=scores[0],scores[later]
            delta=float(after.mean()-before.mean())
            split=[float(after[i::2].mean()-before[i::2].mean()) for i in (0,1)]
            arrays.update({f"time_s_{scan}":times,f"z_m_{scan}":grid,f"C_m2_per_s2_{scan}":corr})
            summary["scans"][scan]={"condition":label,"raw_md5":checksum,
                                    "total_profiles":sum(shots),"time_points":len(times),
                                    "profiles_by_time":shots,"positions_after_difference":len(grid),
                                    "early_time_ms":later,"short_pairs":nshort,"long_pairs":nlong,
                                    "D0":float(before.mean()),"D_early":float(after.mean()),
                                    "delta_D":delta,"alternating_shot_split_delta_D":split,
                                    "SE_delta_D":float(np.sqrt(after.var(ddof=1)/len(after)
                                                            +before.var(ddof=1)/len(before)))}
            arrays.update({f"score_t0_{scan}":before,f"score_early_{scan}":after})
    summary["total_profiles"]=sum(v["total_profiles"] for v in summary["scans"].values())
    summary["total_matrices"]=sum(v["time_points"] for v in summary["scans"].values())
    (ROOT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    np.savez_compressed(ROOT/"correlations.npz",**arrays)
    plot(arrays,ROOT/"correlations.png")


if __name__=="__main__":
    main()
