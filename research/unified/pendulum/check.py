"""Reanalyze simultaneous measurements of two angles in three physical double-pendulum runs."""
import argparse
import csv
import hashlib
import io
import json
from itertools import product
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.signal import savgol_filter

URL="https://data.mendeley.com/public-files/datasets/7yd2ntbh3w/files/91cc2fa5-2640-404b-8696-05f0aede2f88/file_downloaded"
SHA="1e998d549726528d36a0de81f7e93b8756b10b53d18b2bbeaf08194fb22b8564"
PARAM=np.array([.116,.0715,.000245,.1719])       # m_9, rbar_9, Ibar_9, ell_u
TOL=np.array([.002,.0004,.000005,.0003])          # Table 6 component tolerances
GRAV=np.array([0.,-9.80665])
START,STOP=6.,70.


def read_input(path):
    if path is None:
        with urlopen(Request(URL,headers={"User-Agent":"Mozilla/5.0"}),timeout=120) as f:
            b=f.read()
    else:
        b=path.read_bytes()
    assert hashlib.sha256(b).hexdigest()==SHA
    trials=[]
    with ZipFile(io.BytesIO(b)) as z:
        for trial in (1,2,3):
            values=[]
            for kind,link in [("mean",0),("mean",1),("std",0),("std",1)]:
                arr=np.load(io.BytesIO(z.read(f"Video_Tracking_Data/Trial{trial}/DP{kind}_data_RB{link}.npy")),allow_pickle=False)
                if values: np.testing.assert_array_equal(arr[0],values[0][0])
                values.append(arr)
            t=values[0][0]
            np.testing.assert_allclose(np.diff(t),.002,atol=1e-12,rtol=0)
            trials.append((t, *(v[1] for v in values)))
    return trials


def kinematics(trial,window=31):
    t,upper,lower,_,_=trial
    theta=np.deg2rad(np.stack([upper,lower],axis=1))
    dt=t[1]-t[0]
    # Angles in the deposited file are continuous across turns.
    assert np.max(abs(np.diff(theta,axis=0)))<np.pi
    smooth,vel,acc=[savgol_filter(theta,window,4,deriv=k,delta=dt,axis=0) for k in range(3)]
    e=np.stack([np.sin(smooth),-np.cos(smooth)],axis=-1)
    tangent=np.stack([np.cos(smooth),np.sin(smooth)],axis=-1)
    return t,e,tangent,vel,acc


def components(kin,parameters=PARAM,shift=0.):
    t,e,n,v,b=kin
    m,d,ic,length=parameters
    idx=np.clip(np.arange(len(t))+round(shift/(t[1]-t[0])),0,len(t)-1)
    ip=ic+m*d*d
    pivot_v=length*v[:,0,None]*n[:,0]
    pivot_a=length*(b[:,0,None]*n[:,0]-v[:,0,None]**2*e[:,0])
    com=length*e[:,0]+d*e[:,1]
    com_v=pivot_v+d*v[:,1,None]*n[:,1]
    # Monitor physical lower-bar energy and its energy relative to the translating hinge.
    lab=m*np.sum(com_v**2,axis=1)/2+ic*v[:,1]**2/2-m*(com@GRAV)
    relative=ip*v[:,1]**2/2-m*d*(e[:,1]@GRAV)
    # Predict the lower angular acceleration by pin torque balance using only measured
    # upper acceleration and lower angle, without taking two derivatives of the lower angle.
    angular=m*d*np.sum((GRAV-pivot_a[idx])*n[:,1],axis=1)/ip
    force=m*(pivot_a[idx]+d*(angular[:,None]*n[:,1]-v[:,1,None]**2*e[:,1])-GRAV)
    power=np.sum(force*pivot_v[idx],axis=1)
    pseudo=-m*d*v[:,1]*np.sum(pivot_a[idx]*n[:,1],axis=1)
    return lab,relative,cumulative_trapezoid(power,t,initial=0),cumulative_trapezoid(pseudo,t,initial=0)


def increments(kin,parameters=PARAM,shift=0.,duration=.25):
    dt=kin[0][1]-kin[0][0]
    indices=np.arange(round(START/dt),round(STOP/dt)+1,round(duration/dt))
    return tuple(np.diff(a[indices]) for a in components(kin,parameters,shift))


def rms(x):
    return float(np.sqrt(np.mean(x*x)))


def stat(observed,work):
    return {"no_work_rms_J":rms(observed),"work_error_rms_J":rms(work-observed),
            "normalized_error":rms(work-observed)/rms(observed),"pearson":float(np.corrcoef(observed,work)[0,1]),
            "observed_gain_count":int(sum(observed>0)),"observed_loss_count":int(sum(observed<0)),
            "min_energy_increment_J":float(np.min(observed)),"max_energy_increment_J":float(np.max(observed))}


def conditional_interval(obs,pred,rng):
    # Resample entire 2-second groups of paired, nonoverlapping increments within each record.
    # Descriptive conditional intervals; nonstationary decays limit population interpretation.
    oo=obs.reshape(-1,8); ee=(obs-pred).reshape(-1,8)
    draw=rng.integers(0,len(oo),size=(1000,len(oo)))
    ratios=np.sqrt(np.mean(ee[draw]**2,axis=(1,2))/np.mean(oo[draw]**2,axis=(1,2)))
    return np.quantile(ratios,[.025,.975]).tolist()


def output_csv(path,rows):
    with path.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)


def endpoint_indices(kin):
    dt=kin[0][1]-kin[0][0]
    return np.arange(round(START/dt),round(STOP/dt)+1,round(.25/dt))


def train_inertia(trial):
    k=kinematics(trial)
    indices=endpoint_indices(k)
    _,relative,_,work=increments(k)
    basis=.5*np.diff(k[3][indices,1]**2)
    mismatch=work-relative
    correction=np.dot(basis,mismatch)/np.dot(basis,basis)
    calibrated=PARAM.copy()
    calibrated[2]+=correction
    rng=np.random.default_rng(7720)
    indices=rng.integers(0,len(basis)//8,size=(1000,len(basis)//8))
    x=basis.reshape(-1,8)[indices];y=mismatch.reshape(-1,8)[indices]
    resampled=PARAM[2]+np.sum(x*y,axis=(1,2))/np.sum(x*x,axis=(1,2))
    return calibrated,np.quantile(resampled,[.025,.975]).tolist()


def main(source,out):
    out.mkdir(exist_ok=True,parents=True)
    trials=read_input(source)
    effective,inertia_limits=train_inertia(trials[0])
    results=[]; windows=[]; sensitivity=[]
    rng=np.random.default_rng(12612020)
    for number,trial in enumerate(trials,1):
        k=kinematics(trial)
        obs,rel,pred,rpred=increments(k)
        _,_,lagged,rlagged=increments(k,shift=.25)
        info={"trial":number,"lab":stat(obs,pred),"relative":stat(rel,rpred),
              "shift_025_lab_error":stat(obs,lagged)["normalized_error"],
              "shift_025_relative_error":stat(rel,rlagged)["normalized_error"],
              "lab_block_resampling_interval":conditional_interval(obs,pred,rng),
              "relative_block_resampling_interval":conditional_interval(rel,rpred,rng)}
        cal_lab,cal_rel,cal_pred,cal_rpred=increments(k,effective)
        info["trial1_effective_lab"]=stat(cal_lab,cal_pred)
        info["trial1_effective_relative"]=stat(cal_rel,cal_rpred)
        m,_,_,length=PARAM
        transport=m*(.5*(length*k[3][:,0])**2-(length*k[1][:,0,:])@GRAV)
        info["upper_translation_only_error"]=stat(obs,np.diff(transport[endpoint_indices(k)]))["normalized_error"]
        included=(trial[0]>=START)&(trial[0]<=STOP)
        info["marker_angle_sd_95th_deg"]=[float(np.quantile(arr[included],.95)) for arr in trial[3:5]]
        for w in (21,31,41,51):
            kin=kinematics(trial,w)
            for lag in (-.25,0.,.25):
                for duration in (.128,.25,.5):
                    a,b,c,d=increments(kin,shift=lag,duration=duration)
                    sensitivity.append(dict(trial=number,savgol_samples=w,lag_s=lag,horizon_s=duration,
                                            lab_error=stat(a,c)["normalized_error"],relative_error=stat(b,d)["normalized_error"]))
        bounds=[[],[]]
        for signs in product((-1,1),repeat=4):
            a,b,c,d=increments(k,PARAM+np.array(signs)*TOL)
            bounds[0].append(stat(a,c)["normalized_error"]); bounds[1].append(stat(b,d)["normalized_error"])
        info["component_tolerance_corner_ranges"]=[[min(a),max(a)] for a in bounds]
        results.append(info)
        for i,(de,work,re,rwork,fake) in enumerate(zip(obs,pred,rel,rpred,lagged)):
            windows.append(dict(trial=number,t_start_s=START+i*.25,lab_delta_E_J=de,predicted_hinge_work_J=work,
                                hinge_frame_delta_E_J=re,predicted_inertial_work_J=rwork,shifted_work_J=fake,
                                effective_inertia_lab_delta_E_J=cal_lab[i],effective_inertia_predicted_work_J=cal_pred[i]))
    output_csv(out/"increments.csv",windows)
    output_csv(out/"sensitivity.csv",sensitivity)
    summary={"source_doi":"10.17632/7yd2ntbh3w.1","source_sha256":SHA,"trial_rows":38827,
             "dt_s":.002,"analysis_s":[START,STOP],"nonoverlapping_intervals_per_trial":len(windows)//3,
             "parameters":dict(zip(("mass_kg","com_radius_m","com_inertia_kg_m2","hinge_radius_m"),PARAM)),
             "effective_inertia_trial1_kg_m2":effective[2],"effective_inertia_resampling_interval":inertia_limits,
             "results":results}
    (out/"results.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    fig,(ax,bx)=plt.subplots(1,2,figsize=(8.4,2.7),layout="constrained")
    for number,color,marker in [(1,"#176a7f","o"),(2,"#bb642d","x"),(3,"#684f86","+")]:
        r=[w for w in windows if w["trial"]==number]
        ax.scatter([x["predicted_hinge_work_J"] for x in r],[x["lab_delta_E_J"] for x in r],
                   s=10,marker=marker,color=color,alpha=.58,label=f"Run {number}")
    ax.axline((0,0),slope=1,lw=.9,color="#555555",zorder=0)
    ax.set(xlabel="Predicted pin work (J)",ylabel="Lower-bar energy change (J)")
    ax.legend(fontsize=7,frameon=False)
    for offset,field,color,title in [(-.23,"lab","#176a7f","Pin work"),(0,"shift_025_lab_error","#bb642d","Shifted +0.25 s"),(.23,"zero","#777777","Zero work")]:
        scores=[v["lab"]["normalized_error"] if field=="lab" else 1. if field=="zero" else v[field] for v in results]
        bx.bar(np.arange(1,4)+offset,scores,width=.21,color=color,label=title)
    bx.set(xlabel="Experimental run",ylabel="Normalized RMS error",xticks=[1,2,3])
    bx.legend(fontsize=7,frameon=False)
    for axis in (ax,bx):axis.spines[["top","right"]].set_visible(False)
    fig.savefig(out/"measured_work.png",dpi=205,bbox_inches="tight")
    plt.close(fig)
    print(json.dumps(summary,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,help="Optional local Video_Tracking_Data.zip; otherwise download and check SHA-256")
    p.add_argument("--out",type=Path,default=Path(__file__).resolve().parent)
    args=p.parse_args();main(args.source,args.out)
