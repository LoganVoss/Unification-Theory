"""Re-score published heterodyne observations of a Kerr fibre with a signed flux law."""
import argparse
import csv
import hashlib
import io
import json
import urllib.request
from pathlib import Path

import pymupdf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy.signal import find_peaks

HERE = Path(__file__).resolve().parent
URL = ("https://phlam.univ-lille.fr/fileadmin/user_upload/laboratoires/phlam/"
       "5.Vie_du_labo/Actualite/Archive/2018/05.Mai/03-05-2018_Nature_Photonics_"
       "Fermi_Pasta/mussot_et_al-2018-nature_photonics.pdf")
SHA = "d25e435242f5cee1876f953ec0dfc91b6a4f8e1d747375769e4986437de3fb08"
GAMMA = 1.3  # per (watt km), source Fig. 2
PUMP = .450
SIDE_PAIR = 2 * .0636  # Each injected sideband in the Methods.
# Embedded raster and vector axes recovered from physical tick locations in Fig. 4.
# Fields: object ID, rendered x origin (PDF pt at z=0 km), y origin, units/pt.
PANELS = {
    "phase_0": ((136,138.2094,206.1055,-1/55.8045), (140,138.2771,250.469,-1/26.927)),
    "phase_pi2": ((141,136.9021,365.2464,-1/55.8064), (139,137.0418,431.6554,-2/17.8436))
}


def extract(doc, args, chroma, power):
    obj, x0, y0, slope = args
    image = doc.extract_image(obj)
    rgb = np.asarray(Image.open(io.BytesIO(image["image"])).convert("RGB"),int)
    h,w,_ = rgb.shape
    colored = np.ptp(rgb,axis=2)>chroma
    info = next(im for im in doc[4].get_image_info(xrefs=True) if im["xref"]==obj)
    left,top,right,bottom = info["bbox"]
    z = (left+(np.arange(w)+.5)*(right-left)/w-x0) / (34.884/2)
    positions, spans = [], []
    for i in range(w):
        ys = np.flatnonzero(colored[:,i])
        if obj==139 and i<88:
            ys=ys[ys>140]  # remove the rainbow drawn inside the legend
        if len(ys)<3:
            spans.append(np.nan)
            positions.append([np.nan,np.nan])
            continue
        spans.append(np.ptp(ys))
        if power:
            # A single colored band is shared at an actual branch crossing.
            # Otherwise split at the largest white gap between the two traces.
            split=int(np.argmax(np.diff(ys)))
            if ys[split+1]-ys[split]>3:
                pair=[np.median(ys[:split+1]),np.median(ys[split+1:])]
            else:
                pair=[np.median(ys)]*2
        else:
            pair=[np.median(ys)]*2
        positions.append(pair)
    positions=np.asarray(positions)
    if power:
        pick=find_peaks(-np.nan_to_num(spans,nan=300),distance=52,prominence=30)[0]
        crossings=pick[(z[pick]>.35)&(z[pick]<7.65)]
        assert len(crossings)==(4 if obj==136 else 3)
        swapped=np.searchsorted(crossings,np.arange(w)) % 2 == 1
        positions[swapped]=positions[swapped,::-1]
    data=(top+(positions+.5)*(bottom-top)/h-y0)*slope
    if obj==139:
        data+=2  # phase-pi/2 panel y0 corresponds to 2 rad
    out_z=np.round(np.arange(.20,7.601,.025),3)
    out=[]
    for v in data.T:
        ok=np.isfinite(v)
        out.append(np.interp(out_z,z[ok],v[ok]))
    return out_z, np.asarray(out)


def measurements(doc,branch,chroma):
    amp,phase=PANELS[branch]
    z,powers=extract(doc,amp,chroma,True)
    _,phase_values=extract(doc,phase,chroma,False)
    # The source normalizes each drawn power independently. Restore both scales
    # at launch using its measured powers and the nearly flat first trace segment.
    launch=z<=.25
    p0,p1=powers / np.median(powers[:,launch],axis=1)[:,None]
    return z,p0*PUMP,p1*SIDE_PAIR,phase_values[0]


def signed_windows(z,p,s,phase,width,start=.35,stop=7.35):
    # Integrate in the propagation variable. At a deep pump minimum, powers
    # remain bounded and introduce no unstable logarithmic division.
    records=[]
    for a in np.arange(start,stop-width+.001,width):
        b=a+width
        zz=np.r_[a,z[(z>a+1e-8)&(z<b-1e-8)],b]
        pp,ss,ph=[np.interp(zz,z,v) for v in (p,s,phase)]
        measured=ss[-1]-ss[0],-(pp[-1]-pp[0])
        weight=2*GAMMA*pp*ss
        predictions=[-np.trapezoid(weight*np.sin(n*ph),zz) for n in (2,1)]
        records.append([a,b,*measured,*predictions])
    return np.asarray(records)


def scores(rs):
    obs=rs[:,2:4]
    flux=rs[:,4,None]
    def err(pred):
        return (np.linalg.norm(obs-pred,axis=0)/np.linalg.norm(obs,axis=0)).tolist()
    def gain(pred):
        x=pred.ravel()
        return ((x @ obs)/(x @ x)).tolist()
    return {"windows":len(rs),"sign_agreement_counts":np.sum(np.sign(obs)==np.sign(flux),axis=0).tolist(),
            "predicted_current_NRMSE":err(flux),"opposite_sign_NRMSE":err(-flux),
            "single_angle_NRMSE":err(rs[:,5,None]), "fitted_multiplier_diagnostic":gain(flux),
            "measured_pump_side_flux_correlation":float(np.corrcoef(obs.T)[0,1]),
            "nrmse_measured_pair_imbalance":float(np.linalg.norm(obs[:,0]-obs[:,1])/np.linalg.norm(obs[:,0]))}


def run(source):
    raw=source.read_bytes() if source else urllib.request.urlopen(URL,timeout=30).read()
    assert hashlib.sha256(raw).hexdigest()==SHA
    by_branch={}
    summary={"doi":"10.1038/s41566-018-0136-1","pdf_sha256":SHA,
             "kerr_per_W_km":GAMMA,"pump_W":PUMP,"injected_side_pair_W":SIDE_PAIR,"tests":{}}
    with pymupdf.open(stream=raw,filetype="pdf") as doc:
        for branch in PANELS:
            z,p,s,phase=measurements(doc,branch,30)
            rs=signed_windows(z,p,s,phase,.5)
            by_branch[branch]=(z,p,s,phase,rs)
            result=scores(rs)
            result["sensitivity"]={}
            for chroma in [20,30,45]:
                zz,pp,ss,ph=measurements(doc,branch,chroma)
                for width in [.4,.5,.7]:
                    result["sensitivity"][f"chroma{chroma}_width{width}"]=scores(signed_windows(zz,pp,ss,ph,width))
            summary["tests"][branch]=result
    with (HERE / "optical_restored_spatial_curves.csv").open("w", newline="") as dest:
        writer = csv.writer(dest)
        writer.writerow(["launch", "distance_km", "restored_pump_W",
                         "restored_symmetric_sideband_pair_W", "relative_phase_rad"])
        for branch, (z, pump, pair, phase, _) in by_branch.items():
            writer.writerows((branch, *row) for row in zip(z, pump, pair, phase))
    with (HERE/"optical_windows.csv").open("w",newline="") as dest:
        writer=csv.writer(dest)
        writer.writerow(["launch","z1_km","z2_km","observed_pair_change_W","observed_negative_pump_change_W","predicted_quartic_W","single_angle_control_W"])
        for branch,(_,_,_,_,rs) in by_branch.items():
            for row in rs: writer.writerow([branch,*row])
    (HERE/"optical_results.json").write_text(json.dumps(summary,indent=2)+"\n")
    fig,axes=plt.subplots(2,2,figsize=(8,5.1),sharex=True,layout="constrained")
    for i,(name,(z,p,s,phase,rs)) in enumerate(by_branch.items()):
        ax=axes[0,i]
        ax.plot(z,p,color="#235490",label="pump")
        ax.plot(z,s,color="#a34e24",label="first sideband pair")
        ax.set_title(("Initial relative phase 0","Initial relative phase π/2")[i],fontsize=11)
        ax.set_ylabel("Optical power (W)")
        if i==0: ax.legend(frameon=False,fontsize=8)
        ax=axes[1,i]; xx=(rs[:,0]+rs[:,1])/2
        ax.axhline(0,color="0.8",lw=1)
        ax.plot(xx,1000*rs[:,4],color="#27655c",marker=".",lw=1.3,label="Kerr law from phase")
        ax.plot(xx,1000*rs[:,2],"o",ms=4,color="#a34e24",label="sideband gain")
        ax.plot(xx,1000*rs[:,3],"x",ms=4,color="#235490",label="pump loss")
        if i==0: ax.legend(frameon=False,fontsize=7,loc="lower left")
        ax.set(xlabel="Fibre distance (km)",ylabel="Change per 0.5 km (mW)")
    for a in axes.flat: a.spines[["top","right"]].set_visible(False)
    fig.savefig(HERE/"kerr_exchange.pdf",metadata={"CreationDate":None})
    for k,v in summary["tests"].items():
        print(k,{x:y for x,y in v.items() if x!="sensitivity"})

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path)
    run(parser.parse_args().source)
