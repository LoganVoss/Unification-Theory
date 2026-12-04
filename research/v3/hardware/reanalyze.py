"""Reanalyze twelve published physical measurements from Sun et al. Figure 1c,d.

    python reanalyze.py                 # reproduce from the distributed digitization
    python reanalyze.py --pdf PATH      # independently extract from the original PDF

Use the versioned open-access source identified below with PyMuPDF for extraction.
The original figure is CC BY 4.0. Dot centres are measured outcomes. Its fitted
lines are excluded. The code reads the two horizontal/vertical axis tick marks
and the error-bar vector on every point in PDF page coordinates.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC5013651.1/PMC5013651.1.pdf"
SOURCE_SHA = "c5d2bb999bae66022868fbd6f45d07a0a6f8bd38c060cf4ddbcf8a4e72f4fd40"
# Axis, dot, bar object indices on the published page use the PDF painting order.
PANELS = {
    "plate": dict(x_tick=[191,193,450],y_tick=[196,198,16],dots=range(228,234),
                  bars=range(211,217),omega=198780.9,gamma=1.87),
    "beam": dict(x_tick=[13,15,6000],y_tick=[18,20,14],dots=range(180,186),
                 bars=range(163,169),omega=6331449.,gamma=115.)
}
FIELDS = ["response","index","pdf_x_pt","pdf_y_pt","drive_amplitude_squared_nm2",
          "scaled_frequency_shift","plot_bar_halfheight_scaled","plot_bar_center_scaled"]

def extract(path):
    import pymupdf
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SOURCE_SHA:
        raise ValueError("Use the archived PMC PDF version and SHA in README.")
    document = pymupdf.open(path)
    paths = {d["seqno"]:d for d in document[2].get_drawings()}
    rows = []
    for panel, cfg in PANELS.items():
        x0, x1, xval = cfg["x_tick"]
        y0, y1, yval = cfg["y_tick"]
        xbase, xend = [paths[v]["rect"].x0 for v in [x0,x1]]
        ybase, yend = [paths[v]["rect"].y0 for v in [y0,y1]]
        for j,(dot_idx,bar_idx) in enumerate(zip(cfg["dots"],cfg["bars"])):
            dot,bar = paths[dot_idx],paths[bar_idx]
            if len(dot["items"])!=4 or dot["fill"]!=(0,0,0) or bar["rect"].width>.001:
                raise ValueError("Bad extraction geometry")
            dot=dot["rect"]
            xp,yp=(dot.x0+dot.x1)/2,(dot.y0+dot.y1)/2
            x=(xp-xbase)/(xend-xbase)*xval
            y=(yp-ybase)/(yend-ybase)*yval
            sigma=bar["rect"].height/2/abs(yend-ybase)*yval
            bar_center_pdf=(bar["rect"].y0+bar["rect"].y1)/2
            bar_center=(bar_center_pdf-ybase)/(yend-ybase)*yval
            rows.append([panel,j,xp,yp,x,y,sigma,bar_center])
    with (ROOT/"sun_fig1_points.csv").open("w",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(FIELDS)
        writer.writerows(rows)

def fit_and_score(x,y,power):
    xmodel=x**power
    train=xmodel[:4]
    slope=(train@y[:4])/(train@train)
    errors=slope*xmodel[4:]-y[4:]
    return slope,errors,np.linalg.norm(errors)/np.linalg.norm(y[4:])

def required_bar_multiplier(x,y,err):
    # A line with an arbitrary intercept exists iff all intervals on the
    # pairwise slopes intersect. This follows by eliminating the intercept.
    i,j=np.triu_indices(len(x),1)
    dx=x[j]-x[i]
    slopes=(y[j]-y[i])/dx
    widths=(err[j]+err[i])/dx
    lo,hi=0.,100.
    for _ in range(80):
        middle=(lo+hi)/2
        if np.max(slopes-middle*widths)<=np.min(slopes+middle*widths):
            hi=middle
        else:
            lo=middle
    return hi

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf",type=Path)
    args=parser.parse_args()
    if args.pdf is not None:
        extract(args.pdf)
    with (ROOT/"sun_fig1_points.csv").open() as f:
        rows=list(csv.DictReader(f))
    fig,axes=plt.subplots(1,2,figsize=(7.8,2.95),layout="constrained")
    results={}
    for ax,(panel,cfg) in zip(axes,PANELS.items()):
        selected=[r for r in rows if r["response"]==panel]
        if [int(r["index"]) for r in selected]!=list(range(6)):
            raise ValueError("Missing or unordered markers")
        x,y,err,bar_center=np.array([[float(r[k]) for k in FIELDS[4:]] for r in selected]).T
        # Figure ordinates are shifts relative to the zero-drive baseline. Subtract
        # baseline in each coordinate to remove vector-placement rounding at origin.
        x=x-x[0]
        bar_center=bar_center-y[0]
        y=y-y[0]
        slope,residual,score=fit_and_score(x,y,1)
        alt,alt_residual,alt_score=fit_and_score(x,y,.5)
        full_slope=x@y/(x@x)
        effective_coefficient=4*cfg["omega"]*cfg["gamma"]*full_slope*1e18
        # Retain the quadratic correction to frequency itself if the effective
        # averaged spring is exactly affine in A². Enclose asymmetric transformed
        # bars exactly, retaining both mapped endpoints.
        curvature=cfg["gamma"]/(2*cfg["omega"])
        trans=lambda y: y+curvature*y**2
        bar_lo=trans(bar_center-err)
        bar_hi=trans(bar_center+err)
        transformed=(bar_lo+bar_hi)/2
        transformed_err=(bar_hi-bar_lo)/2
        results[panel]=dict(train_count=4,extrapolation_count=2,slope_low=slope,
                            slope_all=full_slope,
                            heldout_nrmse_amplitude_squared=score,
                            heldout_nrmse_amplitude=alt_score,
                            squared_model_residuals=residual.tolist(),
                            drawn_bar_halfheights=err[4:].tolist(),
                            residual_over_plotted_halfheight=(residual/err[4:]).tolist(),
                            inferred_acceleration_coupling_per_m2s2=effective_coefficient,
                            min_bar_multiplier_any_affine_line=required_bar_multiplier(x,bar_center,err),
                            min_bar_multiplier_excluding_origin=required_bar_multiplier(
                                x[1:],bar_center[1:],err[1:]),
                            squared_frequency_min_bar_multiplier=required_bar_multiplier(x,transformed,transformed_err),
                            max_fractional_frequency_shift=cfg["gamma"]*max(y)/cfg["omega"],
                            full_fit_R2=1-np.sum((y-x*full_slope)**2)/np.sum((y-y.mean())**2))
        xs=np.linspace(0,x.max(),201)
        ax.plot(xs,slope*xs,color="#006a78",label="Fit to squared amplitude")
        ax.plot(xs,alt*np.sqrt(xs),linestyle="--",color="#ab4b2a",label="Fit to amplitude")
        ax.scatter(x[:4],y[:4],color="#303a43",s=21,label="Lower four")
        ax.scatter(x[4:],y[4:],facecolors="white",edgecolors="#303a43",s=40,
                   zorder=5,label="Upper two")
        ax.set_title("Plate response" if panel=="plate" else "Beam response",loc="left")
        ax.set_xlabel(("Beam" if panel=="plate" else "Plate")+" amplitude squared (nm²)")
        ax.set_ylabel("Frequency shift / damping rate")
        ax.spines[["right","top"]].set_visible(False)
        ax.legend(fontsize=7,loc="upper left")
    results["implied_effective_mass_ratio_plate_to_beam"]=(results["beam"]["inferred_acceleration_coupling_per_m2s2"]/
                                                            results["plate"]["inferred_acceleration_coupling_per_m2s2"])
    (ROOT/"sun_fig1_results.json").write_text(json.dumps(results,indent=2)+"\n")
    fig.savefig(ROOT/"hardware.png",dpi=190)
    plt.close(fig)
    print(json.dumps(results,indent=2))
if __name__=="__main__":
    main()
