"""Portable measured-input-only SI work ledgers. Does not import the synthetic plant."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from scipy.signal import savgol_filter

HERE = Path(__file__).resolve().parent
CFG = json.loads((HERE/"protocol.json").read_text())
U = json.loads((HERE/"uncertainty.json").read_text())

def table(path):
    return np.genfromtxt(path,names=True,delimiter=",",dtype=None,encoding="utf8")

def calibrate(folder):
    cal=table(folder/"calibration.csv")
    channels={}
    for ch in np.unique(cal["channel"]):
        s=cal[cal["channel"]==ch]
        gain,offset=np.polyfit(s["reading_V"],s["reference_SI"],1)
        channels[ch]=(float(gain),float(offset))
    def physical(c,z):return channels[c][0]*z+channels[c][1]
    s=table(folder/"static.csv")
    x=physical("X",s["X_V"]);w=physical("W",s["W_V"])
    targets=[physical("static_"+i,s["holding_"+i+"_V"]) for i in "XW"]
    fits=[np.linalg.lstsq(np.column_stack((a,a*b*b,np.ones_like(a))),f,rcond=None)[0]
          for a,b,f in ((x,w,targets[0]),(w,x,targets[1]))]
    static_rms=[np.sqrt(np.mean((y-(f[0]*a+f[1]*a*b*b+f[2]))**2))
                for y,f,a,b in zip(targets,fits,(x,w),(w,x))]
    drag=table(folder/"drag.csv")
    ds=[]
    for i in "XW":
        rec=drag[drag['axis']==i]
        ds.append(np.polyfit(rec['reference_velocity_m_s'],physical('port_'+i,rec['holding_force_V']),1)[0])
    met=table(folder/"metrology.csv")
    val={r["name"]:r["nominal"] for r in met}
    spread={r["name"]:r["conditional_half_width"] for r in met}
    model=dict(**val,k=np.array([f[0] for f in fits]),g=float(np.mean([f[1] for f in fits])),drag=np.array(ds))
    record=dict(channels=channels,static_stiffness_N_m=model["k"].tolist(),
                force_coefficients_N_m3=[float(f[1]) for f in fits],static_force_rms_N=static_rms,
                fitted_drag_Ns_m=ds,metrology=val)
    return physical,model,spread,record

def derive(z,order):
    return savgol_filter(z,CFG['savgol_points'],CFG['savgol_order'],deriv=order,
                         delta=1/CFG['sample_rate_Hz'],axis=0)

def window_integrals(samples):
    # The 250 ms boundaries alternate between exact samples and half-samples.
    # Integrate piecewise linear sampled power to each exact boundary.
    dt=1/CFG["sample_rate_Hz"]; n=len(samples)
    integral=np.vstack([np.zeros(samples.shape[1]),np.cumsum((samples[:-1]+samples[1:])*dt/2,axis=0)])
    edges=np.arange(CFG["window_start_s"],CFG["window_end_s"]+.01,CFG["window_width_s"])
    idx=np.floor(edges/dt).astype(int);frac=edges/dt-idx
    partial=dt*frac[:,None]*(samples[idx]+.5*frac[:,None]*(samples[idx+1]-samples[idx]))
    return np.diff(integral[idx]+partial,axis=0)

def endpoint_diffs(t,energy):
    edges=np.arange(CFG["window_start_s"],CFG["window_end_s"]+.01,CFG["window_width_s"])
    return np.stack([np.diff(np.interp(edges,t,col)) for col in energy.T],axis=1)

def ledger(t,read,p):
    x,w,y=derive(read[:,:3],0).T
    v,h,vy=derive(read[:,:3],1).T
    ax,aw,ay=derive(read[:,:3],2).T
    L=p["L"]; th=L/(L*L+w*w)
    thp=-2*L*w/(L*L+w*w)**2
    inertX=-p["m_y"]*ay*w/L
    inertW=-p["m_y"]*ay*x/L-p["J"]*((th**2-1/L**2)*aw+th*thp*h*h)
    ex=(p["M_X"]*v*v+p["k"][0]*x*x)/2
    ew=(p["M_W"]*h*h+p["k"][1]*w*w)/2
    e_int=.5*p["g"]*x*x*w*w
    kin_aux=.5*p["m_y"]*vy*vy+.5*p["J"]*((th*h)**2-(h/L)**2)
    increments=endpoint_diffs(t,np.column_stack((ex,ew,e_int,kin_aux)))
    powers=np.column_stack((read[:,3]*v,read[:,4]*h,p["drag"][0]*v*v,p["drag"][1]*h*h,
                            inertX*v,inertW*h,-p["g"]*x*w*w*v,-p["g"]*w*x*x*h,abs(v),abs(h)))
    work=window_integrals(powers)
    b0=increments[:,0]-work[:,0]+work[:,2]-work[:,4]
    b1=increments[:,1]+increments[:,2]-work[:,1]+work[:,3]-work[:,5]
    total=increments.sum(axis=1)-work[:,:2].sum(axis=1)+work[:,2:4].sum(axis=1)
    return dict(inc=increments,work=work,B=np.column_stack((b0,b1)),S=work[:,6],closed=total,
                y_kinematic_rms=float(np.sqrt(np.mean((y-x*w/L)**2))))

def shift(t,z,s):return np.interp(t+s,t,z)

def nuisance(t,raw,model,spread,rng):
    pert=raw.copy()
    def draw(scale,shape=None):return rng.uniform(-1,1,shape)*scale
    for c in range(5):
        size,gain,offset=(U["white_position_sd_m"][min(c,2)],U['position_fraction'],U['position_offset_m']) if c<3 else (U['white_port_sd_N'],U['port_fraction'],U['port_offset_N'])
        if c==2:gain,offset=U['y_fraction'],U['y_offset_m']
        pert[:,c]=shift(t,pert[:,c],draw(U['residual_sensor_skew_s']))*(1+draw(gain))+draw(offset)+rng.normal(0,size,len(t))
    p={**model}
    for field,sd in spread.items():p[field]+=draw(sd)
    for field,sd in [('k',U['stiffness_fraction']),('g',U['coupling_fraction']),('drag',U['drag_fraction'])]:
        p[field]=model[field]*(1+draw(sd,np.shape(model[field])))
    return ledger(t,pert,p)

def rms(a,axis=0):return np.sqrt(np.mean(np.square(a),axis=axis))

def evaluate(t,raw,p,spread,rng):
    z=ledger(t,raw,p)
    B=z["B"];S=z["S"];target=np.column_stack((S,-S));res=B-target
    errs=[]; tests=[]
    for _ in range(CFG["conditional_uncertainty_draws"]):
        test=nuisance(t,raw,p,spread,rng)
        target_draw=np.column_stack((test['S'],-test['S']))
        r_draw=test['B']-target_draw
        errs.append(r_draw)
        tests.append((np.sum(test['B']*target_draw,axis=0)/np.sum(target_draw**2,axis=0),rms(r_draw)/rms(test['S'])))
    std=np.std(errs,axis=0,ddof=1)
    stray=CFG["external_stray_force_N_per_channel"]*z["work"][:,-2:]
    noise=np.sqrt(np.mean(std**2,axis=0))+rms(stray)
    scale=rms(S);slopes=np.sum(B*target,axis=0)/np.sum(target**2,axis=0)
    rel=rms(res)/scale;snr=scale/noise
    lo,hi=CFG["recoil_slope_window"]
    matching=(np.sign(B)==np.sign(target))
    both_directions=all(np.any(matching[:,ch]&(B[:,ch]>0)) and np.any(matching[:,ch]&(B[:,ch]<0)) for ch in (0,1))
    passed=bool(np.all((slopes>=lo)&(slopes<=hi)) and np.all(rel<CFG["max_relative_rms_each_channel"]) and
                np.all(snr>CFG["min_rms_work_to_conditional_1sigma"]) and both_directions)
    fsign=np.abs(target)>5*std+stray
    correct=(np.sign(B)==np.sign(target))&fsign
    stats=dict(verdict="passes_reciprocal_gates" if passed else "fails_reciprocal_gates",
               signal_rms_J=float(scale),n_positive=int(sum(S>0)),n_negative=int(sum(S<0)),
               slopes=slopes.tolist(),relative_rms=rel.tolist(),conditional_rms_uncertainty_J=noise.tolist(),
               five_times_effective_uncertainty_J=(5*noise).tolist(),signal_to_uncertainty=snr.tolist(),
               nuisance_draws_passing_slope_and_residual_cuts=int(sum(np.all((fit>=lo)&(fit<=hi)) and np.all(err<CFG["max_relative_rms_each_channel"]) for fit,err in tests)),
               resolvable_sign_bins=fsign.sum(axis=0).tolist(),matching_resolved_signs=correct.sum(axis=0).tolist(),
               total_rms_defect_J=float(rms(z["closed"])),external_work_abs_sum_J=np.abs(z["work"][:,:2]).sum(axis=0).tolist(),
               aux_work_rms_J=rms(z["work"][:,4:6]).tolist(),y_constraint_rms_m=z["y_kinematic_rms"])
    return z,std,stray,stats

def write_table(path,headers,rows):
    with path.open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(headers);writer.writerows(rows)

def run(raw_dir,out):
    out.mkdir(exist_ok=True,parents=True)
    physical,model,spread,record=calibrate(raw_dir)
    allruns=table(raw_dir/'observations.csv.gz')
    doc=dict(classification="Synthetic dry run. SI target values and conditional model errors only.",calibration=record,runs={})
    export=[];sens=[];white=[]
    for name in dict.fromkeys(allruns['run']):
        r=allruns[allruns['run']==name]; t=r['t_s']; np.testing.assert_allclose(np.diff(t),1/CFG['sample_rate_Hz'],atol=1e-12,rtol=0)
        raw=np.column_stack([physical(a,r[a+'_V']) for a in ('X','W','y','port_X','port_W')])
        if not (np.all(r['port_X_valid']==1) and np.all(r['port_W_valid']==1) and np.all(np.isfinite(raw))):
            doc["runs"][name]={"verdict":"inconclusive_missing_port"};continue
        if np.any(abs(raw)>[.040,.050,.020,.8,.8]):
            doc["runs"][name]={"verdict":"inconclusive_calibration_range"};continue
        # Identical nuisance seeds make cross-launch comparisons less sensitive to Monte Carlo variation.
        z,std,stray,stats=evaluate(t,raw,model,spread,np.random.default_rng(CFG["conditional_uncertainty_seed"]))
        doc["runs"][name]=stats
        for j in range(len(z["S"])):
            export.append([name,CFG["window_start_s"]+j*CFG["window_width_s"],*z['inc'][j],*z['work'][j,:8],
                           *z["B"][j],z["closed"][j],*std[j],*stray[j]])
        if name=='reciprocal_rest':
            write_table(out/'nominal_trace.csv',['t_s','X_m','W_m','y_m','port_X_N','port_W_N'],zip(t,*raw.T))
            # An additional stress diagnostic; the margins here do not change the decision gates.
            rr=np.random.default_rng(442915)
            for multiple in (0,1,3,10):
                trials=[]
                for _ in range(24):
                    sigma=np.array([*U["white_position_sd_m"],U["white_port_sd_N"],U["white_port_sd_N"]])
                    trial=ledger(t,raw+rr.normal(size=raw.shape)*sigma*multiple,model)
                    s=trial['S']
                    trials.append(rms(trial['B']-np.column_stack((s,-s)))/rms(s))
                trials=np.asarray(trials)
                white.append([multiple,*np.median(trials,axis=0),*np.max(trials,axis=0)])
            for ms in CFG['timing_scenarios_ms']:
                other=raw.copy();other[:,1]=shift(t,other[:,1],ms/1000)
                trial=ledger(t,other,model);s=trial['S'];res=trial['B']-np.column_stack((s,-s))
                sens.append([ms,*rms(res)/rms(s),rms(trial["closed"])])
    write_table(out/'windows.csv',['run','start_s','dE_X_J','dE_W_J','dV_J','dK_aux_J','port_X_J','port_W_J','bath_loss_X_J','bath_loss_W_J','inertial_work_X_J','inertial_work_W_J','predicted_bare_X_J','predicted_bare_W_J','B_X_J','B_W_plus_V_J','total_residual_J','conditional_sd_residual_X_J','conditional_sd_residual_W_J','unmetered_X_bound_J','unmetered_W_bound_J'],export)
    write_table(out/'noise.csv',['added_noise_multiplier','median_relative_rms_X','median_relative_rms_Wplus','max_relative_rms_X','max_relative_rms_Wplus'],white)
    write_table(out/'skew.csv',['delay_W_ms','relative_rms_X','relative_rms_Wplus','total_rms_residual_J'],sens)
    (out/'results.json').write_text(json.dumps(doc,indent=2)+'\n')
    return doc

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--data',type=Path,default=HERE/'data')
    p.add_argument('--out',type=Path,default=HERE/'data');args=p.parse_args()
    results=run(args.data,args.out)
    for name,s in results['runs'].items(): print(name,s['verdict'],s.get('slopes'),s.get('relative_rms'))
