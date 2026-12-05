"""Phase-resolved test on Zhang et al. (2025) synchronized physical voltage records.

Extract the public source workbook with extract.py before running this analysis.
All replications and scenario ranges below are retrospective.
"""
from pathlib import Path
import argparse
import json
import csv
import numpy as np
from scipy.integrate import trapezoid
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent

def thermal_calibration(data,bin_width=40):
    f=(data[:,0]-122.7)*1000  # source kHz to offset in Hz
    power=data[:,[1,3]]**2
    n=len(f)//bin_width*bin_width
    f=f[:n].reshape(-1,bin_width).mean(axis=1)
    power=power[:n].reshape(-1,bin_width,2).mean(axis=1).T
    def residual(p):
        model=p[4:6,None]+p[6:8,None]*(f-f.mean())
        for k in range(2):
            peak=p[8+2*k:10+2*k,None]/(1+((f-p[k])/p[2+k])**2)
            model=model+peak
        return (model-power).ravel()
    fit=least_squares(residual,[21.6,31.2,1.5,1.5,.08,.03,0,0,.25,.25,.2,.2],
                      bounds=([18,27,.1,.1,0,0,-.1,-.1,0,0,0,0],
                              [25,34,5,5,1,1,.1,.1,2,2,2,2]))
    p=fit.x
    # Ratios of fitted Lorentzian heights of both readouts, for both modes.
    # Orthogonality of two mass-normalized undamped modes cancels their mixing
    # angle in the product. Independent modal noise and constant gains are assumed.
    r=((p[8]/p[9])*(p[10]/p[11]))**.25
    return dict(split=float(p[1]-p[0]),gain=float(r),widths=p[2:4].tolist(),
                centers_hz=(p[:2]+122700).tolist(),heights=p[8:].tolist())

def bath_rate(table):
    t,v=table[:,:2].T   # independent deep-asymmetry run at -4.5 V
    baseline=np.median(v[t<.025])
    valid=(v/baseline<=.40)&(v/baseline>=.05)
    return -np.polyfit(t[valid],np.log(v[valid]),1)[0]/(2*np.pi)

def demod(record,block=1000):
    # Analyze only the contiguous first 0.4 s of Fig. 3a,d. The exported longer
    # 20-mV record has a gap outside this interval.
    x=record[np.isfinite(record).all(axis=1)&(record[:,0]<.4)]
    if any(np.max(np.abs(np.diff(x[:,j])-1e-6))>1e-9 for j in (0,2)):
        raise ValueError("Nonuniform input grid in analysis window")
    skew=np.max(np.abs(x[:,0]-x[:,2]))
    n=len(x)//block
    x=x[:n*block].reshape(n,block,4)
    phasors=[]
    for t_col in (0,2):
        th=2*np.pi*122727*x[:,:,t_col]
        design=np.stack([np.cos(th),-np.sin(th),np.ones_like(th)],axis=2)
        transpose=design.transpose(0,2,1)
        coef=np.linalg.solve(transpose@design,transpose@x[:,:,t_col+1,None])[:,:,0]
        phasors.append(coef[:,0]+1j*coef[:,1])
    return x[:,:,0].mean(axis=1),*phasors,skew

def bins(t,z1,z2,gammas,split,gain,phase=0.,window=.01):
    z2=z2*gain*np.exp(-1j*phase)
    u1,u2=abs(z1)**2,abs(z2)**2
    prod=z2*np.conj(z1)
    scale=np.mean((u1+u2)[(t>=.005)&(t<.025)])
    # Integrate primitive energy and phase currents in independent 10 ms bins.
    # Bins share endpoints and therefore must not be used as IID experiments.
    start=np.argmin(abs(t-.0455))
    step=round(window/np.median(np.diff(t)))
    count=round(.170/window)
    rows=[]
    for j in range(count):
        l=start+step*j
        h=l+step
        s=slice(l,h+1)
        tsub=t[s]
        budget=[u[h]-u[l]+4*np.pi*gamma*trapezoid(u[s],tsub)
                for u,gamma in zip((u1,u2),gammas)]
        linear=2*np.pi*split*trapezoid(prod[s].imag,tsub)
        quartic=-trapezoid((prod[s]**2).imag,tsub)
        rows.append([t[l],t[h],*budget,linear,quartic])
    return np.array(rows),scale

def relative_error(a,ref):
    return float(np.linalg.norm(a-ref)/np.linalg.norm(ref))

def report(sets):
    a=sets[0][0]; ref=(a[:,2]-a[:,3])/2
    unconstrained=float(a[:,5]@ref/(a[:,5]@a[:,5]))
    mixed=float(a[:,5]@(ref-a[:,4])/(a[:,5]@a[:,5]))
    out=[]
    for rows,scale in sets:
        b1,b2,linear,q=rows[:,2:].T
        obs=(b1-b2)/2
        joint=np.r_[b1,b2]
        target=np.r_[linear,-linear]
        local_best=float(q@(obs-linear)/(q@q))
        error_min_sq=float(np.sum((obs-linear-local_best*q)**2))
        allowance=(.10*np.linalg.norm(obs))**2-error_min_sq
        local_range=None
        site_rms_bound=None
        if allowance>=0:
            width=float(np.sqrt(allowance/(q@q)))
            local_range=[local_best-width,local_best+width]
            if local_range[0]<=min(0,local_range[1]):
                site_rms_bound=abs(local_range[0])*np.linalg.norm(q)/np.linalg.norm(linear)
        out.append(dict(
            windows=len(linear),energy_scale=scale,
            both_signs_agree=int(np.sum((np.sign(b1)==np.sign(linear))&(np.sign(b2)==-np.sign(linear)))),
            channels_agree=int(np.sum(np.sign(target)==np.sign(joint))),
            reversals=int(np.sum(np.sign(linear)[1:]!=np.sign(linear)[:-1])),
            observed_reversals=int(np.sum(np.sign(obs)[1:]!=np.sign(obs)[:-1])),
            linear_differential_nrmse=relative_error(linear,obs),
            linear_joint_nrmse=relative_error(target,joint),
            quartic_signed_fit_differential_nrmse=relative_error(unconstrained*q,obs),
            nonnegative_quartic_differential_nrmse=relative_error(max(unconstrained,0)*q,obs),
            mixed_train_coefficient=mixed, mixed_local_best_coefficient=local_best,
            mixed_train_differential_nrmse=relative_error(linear+mixed*q,obs),
            site_midpoint_sign_fit_differential_nrmse=relative_error(linear+min(0,mixed)*q,obs),
            mixed_ten_percent_compatibility_range=local_range,
            site_sign_ten_percent_rms_bound=site_rms_bound,
            cumulative_total_defect=float(np.sum(b1+b2)/scale),
            max_per_bin_total_defect=float(np.max(abs(b1+b2))/scale),
            dissipative_ledger_sum1=float(b1.sum()/scale),dissipative_ledger_sum2=float(b2.sum()/scale),
            total_exchange_absolute=float(np.abs(obs).sum()/scale)))
    return unconstrained,out

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("data",type=Path)
    data=np.load(parser.parse_args().data)
    cal=thermal_calibration(data['spectra'])
    damping=[float(bath_rate(data['sym1'])),float(bath_rate(data['sym2']))]
    records=[demod(data['adc'][:,j:j+4]) for j in [0,4]]
    def evaluate(gammas,split,r,phase=0.,blocksets=records):
        return [bins(t,z1,z2,gammas,split,r,phase) for t,z1,z2,_ in blocksets]
    with (ROOT/'phasors.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['drive_mV','t_s','V1_inphase','V1_quadrature','V2_inphase','V2_quadrature'])
        for drive,(times,z1,z2,_) in zip([5,20],records):
            w.writerows(zip(np.full(len(times),drive),times,z1.real,z1.imag,z2.real,z2.imag))
    primary=evaluate(damping,cal['split'],cal['gain'])
    qcoef,summary=report(primary)
    gains={'thermal':cal['gain'],'unit':1.,
           'sweep_endpoint':float(np.median(data['sym1'][:300,2]/data['sym2'][:300,2]))}
    rows=[]
    for gname,r in gains.items():
        for dname,gamma in [('deep',damping),('paper',[1.46]*2),('thermal',cal['widths'])]:
            for bias in [-.05,0.,.05]:
                _,out=report(evaluate(gamma,cal['split'],r,bias))
                rows.append((gname,dname,bias,out))
    with (ROOT/'sensitivity.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['gain_basis','damping_basis','phase_offset_rad','drive_mV','both_correct','linear_NRMSE','quartic_signed_NRMSE','total_budget_defect'])
        for g,d,p,out in rows:
            for drive,run in zip([5,20],out):
                w.writerow([g,d,p,drive,run['both_signs_agree'],run['linear_differential_nrmse'],
                            run['quartic_signed_fit_differential_nrmse'],run['cumulative_total_defect']])
    with (ROOT/'windows.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['drive_mV','start_s','end_s','B1_over_initial','B2_over_initial','linear_over_initial','quartic_signed_over_initial'])
        for drive,(arr,scale) in zip([5,20],primary):
            for t0,t1,b1,b2,p,q in arr:w.writerow([drive,t0,t1,b1/scale,b2/scale,p/scale,q*qcoef/scale])
    demod_check={}
    for samples in [500,2000]:
        rec=[demod(data['adc'][:,j:j+4],samples) for j in [0,4]]
        _,out=report(evaluate(damping,cal['split'],cal['gain'],blocksets=rec))
        demod_check[str(samples)]=[v['linear_differential_nrmse'] for v in out]
    obj=dict(thermal_calibration=cal,thermal_rebinning={str(n):thermal_calibration(data['spectra'],n) for n in (20,80)},
             deep_asymmetry_bath_amplitude_decay_hz=damping,gains=gains,
             maximum_interchannel_time_offset_s=[float(r[-1]) for r in records],
             signed_quartic_coefficient=qcoef,drives_mV=[5,20],outcomes=summary,
             demodulation_block_length_sensitivity=demod_check,
             scenario_ranges={str(d):{key:[min(x[3][i][key] for x in rows),max(x[3][i][key] for x in rows)]
                for key in ('both_signs_agree','linear_differential_nrmse','quartic_signed_fit_differential_nrmse','cumulative_total_defect')} for i,d in enumerate([5,20])})
    (ROOT/'results.json').write_text(json.dumps(obj,indent=2)+'\n')
    print(json.dumps(obj,indent=2))
    render(primary,qcoef)
def render(sets,qcoef):
    fig,axes=plt.subplots(2,2,figsize=(8.3,4.8),layout='constrained',sharex='col')
    colors=['#007980','#b54b2b','#383a44']
    for j,((rows,scale),drive) in enumerate(zip(sets,[5,20])):
        t=500*(rows[:,0]+rows[:,1])
        b1,b2,lin,q=rows[:,2:].T/scale
        ax=axes[0,j]
        ax.plot(t,b1,'o-',ms=3,lw=1,color=colors[0],label='Resonator 1')
        ax.plot(t,-b2,'s--',ms=3,lw=1,color=colors[1],label='Negative resonator 2')
        ax.plot(t,lin,color=colors[2],lw=1.6,label='Phase prediction')
        ax.set_title(f'{drive} mV initial drive',loc='left',weight='bold')
        ax.set_ylabel('Signed balance / initial energy')
        ax=axes[1,j]
        ax.plot(t,(b1-b2)/2,'o',ms=3,color=colors[0],label='Differential balance')
        ax.plot(t,lin,color=colors[2],lw=1.6,label='Linear coupling')
        ax.plot(t,q*qcoef,'--',color=colors[1],lw=1.4,label='Signed quartic fit')
        ax.set_xlabel('Time from record start (ms)')
        ax.set_ylabel('Transfer / initial energy')
        for ax in axes[:,j]:
            ax.axhline(0,color='#888888',lw=.6)
            ax.spines[['top','right']].set_visible(False)
            ax.tick_params(labelsize=8)
    for ax in axes[:,0]:ax.legend(frameon=False,fontsize=7)
    fig.savefig(ROOT/'transfer.png',dpi=200);plt.close(fig)
if __name__=='__main__':main()
