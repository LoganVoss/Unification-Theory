"""Predict absorber acceleration from measured primary acceleration and static stiffness."""
import argparse
import csv
import hashlib
import io
import json
import urllib.request
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import label

HERE=Path(__file__).resolve().parent
BASE="https://ars.els-cdn.com/content/image/1-s2.0-S0022460X06007036-gr"
SHA={4:"ab143959a9a90cca4f7d0a042fb94e4e7f7a58768e53caf05f995ba8408192ec",
     25:"986bf45a7aab9b9691b009992da0b8fab1ac5086ee3e613b477cdfe47cf3ddfe"}
G=9.80665
MASS=.33  # absorber kg, article Sec. 2
DAMPING=5.  # relative damping N s/m, article Sec. 2


def source(n,folder):
    if folder:
        raw=(folder/f"matter-gourdon-{n}.jpg").read_bytes()
    else:
        req=urllib.request.Request(f"{BASE}{n}.jpg",headers={"User-Agent":"Mozilla/5.0"})
        raw=urllib.request.urlopen(req,timeout=30).read()
    assert hashlib.sha256(raw).hexdigest()==SHA[n]
    return np.asarray(Image.open(io.BytesIO(raw)).convert("L"))


def static_calibration(image,threshold,split):
    mask=image<threshold
    # Frame, axis and the printed fit-equation label are outside the point set.
    mask[:109]=False
    mask[306:]=False
    mask[:,:49]=False
    mask[:,332:]=False
    mask[147:175,181:286]=False
    labels,n=label(mask,np.ones((3,3)))
    points=[]
    for index in range(1,n+1):
        y,x=np.where(labels==index)
        if 3<=len(x)<=16 and np.ptp(x)<8 and np.ptp(y)<8:
            points.append(((x.mean()-40)*.005/56,(307.6-y.mean())/42.99))
    points=np.array(sorted(points))
    assert len(points)==12
    q,f=points.T
    train=q<split
    X=np.array([q,q**3]).T
    beta=np.linalg.lstsq(X[train],f[train],rcond=None)[0]
    linear=float(q[train]@f[train]/(q[train]@q[train]))
    def error(y):
        return float(np.linalg.norm((y-f)[~train])/np.linalg.norm(f[~train]))
    stats={"threshold":threshold,"split_m":split,"training_points":int(train.sum()),
           "test_points":int((~train).sum()),"linear_N_per_m":float(beta[0]),
           "cubic_N_per_m3":float(beta[1]),"linear_only_N_per_m":linear,
           "heldout_linear_cubic_nrmse":error(X@beta),"heldout_linear_nrmse":error(q*linear)}
    return points,stats


def readout(image,threshold):
    col=np.arange(57,383)  # exclude the vertical axis and its ticks on each side
    t=(col-53)*6/(385-53)
    signals=[]
    for center,px_per_g,span in [(86.,133.,79),(294.5,132.5,76),(494.8,266.,78)]:
        points=[]
        for x in col:
            rows=np.arange(int(center-span),int(center+span+1))
            if x<75:
                rows=rows[rows>center-span+19]  # panel label above the early signal
            selected=rows[image[rows,x]<threshold]
            points.append(np.median(selected) if len(selected) else np.nan)
        points=np.asarray(points)
        good=np.isfinite(points)
        assert good.sum()>.96*len(points)
        signals.append(G*(center-np.interp(t,t[good],points[good]))/px_per_g)
    return (t,*signals)


def forecast(t,primary,k_linear,k_cubic,q0=0):
    observed_primary=PchipInterpolator(np.r_[0,t],np.r_[0,primary])
    def rhs(time,state):
        q,v=state
        force=DAMPING*v+k_linear*q+k_cubic*q**3
        return v,float(observed_primary(time))-force/MASS
    sol=solve_ivp(rhs,(0,t[-1]),(q0,0),t_eval=t,max_step=.012,rtol=3e-7,atol=1e-9)
    assert sol.success
    q,v=sol.y
    return (DAMPING*v+k_linear*q+k_cubic*q**3)/MASS,q,v


def run(folder):
    calibration=source(4,folder)  # independent experimental static calibration, ordinate in N
    points,cal_stats=static_calibration(calibration,95,.015)
    cal_sensitivity=[static_calibration(calibration,k,split)[1] for k in (75,95,110)
                     for split in (.013,.015,.018)]
    image=source(25,folder)
    t,ctrl,primary,secondary=readout(image,170)
    # Keep the two accelerometers on the attached release together. Panel (a)
    # is a different launch, and retains its own stream and figure time origin.
    trace_files = {
        "mechanical_attached_accelerations.csv": (
            ("figure_time_s", "primary_acceleration_m_s2", "absorber_acceleration_m_s2"),
            zip(t, primary, secondary)),
        "mechanical_no_absorber_control.csv": (
            ("figure_time_s", "primary_acceleration_m_s2"), zip(t, ctrl)),
    }
    for filename, (header, records) in trace_files.items():
        with (HERE / filename).open("w", newline="") as dest:
            writer = csv.writer(dest)
            writer.writerow(header)
            writer.writerows(records)
    mask=(t>=.15)&(t<=3)
    run_results=[]
    outputs={}
    for threshold in [145,170,195]:
        tt,cc,pp,ss=readout(image,threshold)
        for q0 in [-.005,0,.005]:
            for name,(k1,k3) in {"static":(30.,2e5),"no_cubic":(30.,0),"article_reduced":(0.,2e5)}.items():
                predicted,q,v=forecast(tt,pp,k1,k3,q0)
                nrmse=np.linalg.norm(predicted[mask]-ss[mask])/np.linalg.norm(ss[mask])
                rho=np.corrcoef(ss[mask],predicted[mask])[0,1]
                run_results.append(dict(threshold=threshold,initial_relative_mm=1000*q0,law=name,
                                       normalized_RMS_error=nrmse,correlation=rho,
                                       max_relative_displacement_mm=1000*max(abs(q[mask]))))
                if threshold==170 and q0==0: outputs[name]=predicted
    windows=[]
    for a,b in [(.15,.65),(.5,1.5),(1.,2.),(2.,3.),(3.,5.)]:
        z=(t>=a)&(t<=b)
        windows.append({"start_s":a,"end_s":b,
            "attached_over_control_primary_RMS_acceleration":np.linalg.norm(primary[z])/np.linalg.norm(ctrl[z]),
            "measured_absorber_RMS_acceleration_m_s2":float(np.sqrt(np.mean(secondary[z]**2)))})
    summary={"doi":"10.1016/j.jsv.2006.06.074","figure_sha256":SHA,
             "mass_kg":MASS,"relative_damping_Ns_m":DAMPING,"static_linear_N_m":30.,
             "static_cubic_N_m3":2e5,"plotted_time_per_pixel_s":6/332,
             "score_interval_s":[.15,3.],"static_holdout":cal_stats,"static_sensitivity":cal_sensitivity,"matched_control":windows,"sensitivities":run_results}
    (HERE/"mechanical_results.json").write_text(json.dumps(summary,indent=2)+"\n")
    with (HERE/"mechanical_windows.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(windows[0]));writer.writeheader();writer.writerows(windows)
    with (HERE/"static_force.csv").open("w",newline="") as f:
        writer=csv.writer(f);writer.writerow(["extension_m","force_N","split"])
        for qq,ff in points:writer.writerow((qq,ff,"training" if qq<.015 else "evaluation"))
    fig,axs=plt.subplots(1,3,figsize=(10.2,2.9),layout="constrained")
    ax=axs[0]; q,f=points.T;train=q<.015;grid=np.linspace(0,.0255)
    ax.plot(1000*grid,cal_stats["linear_N_per_m"]*grid+cal_stats["cubic_N_per_m3"]*grid**3,
           color="#255e58",label="linear + cubic")
    ax.plot(1000*grid,cal_stats["linear_only_N_per_m"]*grid,"--",color="#8d6855",label="linear")
    ax.plot(1000*q[train],f[train],"o",color="#235490",ms=3)
    ax.plot(1000*q[~train],f[~train],"o",mfc="white",mec="#235490",ms=5,label="held out")
    ax.legend(fontsize=7,frameon=False)
    ax.set(xlabel="Spring extension (mm)",ylabel="Static force (N)")
    a=axs[1]
    a.plot(t,ctrl/G,color="#72787f",lw=1,label="without absorber")
    a.plot(t,primary/G,color="#24558d",lw=1,label="with absorber")
    a.set(xlabel="Time (s)",ylabel="Primary acceleration (g)",xlim=(.15,3))
    a.legend(fontsize=8,frameon=False)
    a=axs[2]
    a.plot(t,outputs['static']/G,color="#9b501d",lw=1.4,label="static spring + damping")
    a.plot(t,secondary/G,color="#255e58",lw=1.2,label="measured absorber")
    a.set(xlabel="Time (s)",ylabel="Absorber acceleration (g)",xlim=(.15,1.5))
    a.legend(fontsize=8,frameon=False)
    for a in axs:a.spines[["top","right"]].set_visible(False)
    fig.savefig(HERE/"free_absorber.pdf",metadata={"CreationDate":None})
    print(cal_stats)
    print(windows)
    print([row for row in run_results if row["threshold"]==170 and row["initial_relative_mm"]==0])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--local-source-folder",type=Path)
    run(parser.parse_args().local_source_folder)
