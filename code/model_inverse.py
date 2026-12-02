"""Recover the uniform carrier from simulated wave readout using a weak-form fit.

Run: python code/model_inverse.py. The estimator sees two noisy probe channels,
sampling times, the onsite frequency and the calibrated lattice wavenumber.
The generating carrier and a second wavelength are withheld from the fit.
"""

import csv
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from model_study import (NU, PERIOD, C0_SQUARED, LAMBDA, REFERENCE, DATA, FIG,
                         BLUE, GOLD, GRAY, INK, style, coefficients, save_csv)

SEED = 490031
SAMPLES_PER_BEAT = 200
NOISE_LEVELS = (0., 0.001, 0.01, 0.05)
REPLICATES = 200
K_TRAIN = .78
K_HOLD = 1.37


def basis(t):
    return np.array([np.ones_like(t),np.cos(2*NU*t),np.sin(2*NU*t)])


def propagate(t,kappa,theta,initial):
    # Keep the data generator in first-order form. theta=(mean, cosine, sine).
    def rhs(time,y):
        c=theta[0]+theta[1]*np.cos(2*NU*time)+theta[2]*np.sin(2*NU*time)
        return np.array([y[1::2],-(NU**2+kappa**2*c)*y[::2]]).T.ravel()
    sol=solve_ivp(rhs,(t[0],t[-1]),initial,t_eval=t,
                  method="DOP853",rtol=3e-12,atol=3e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[::2]


def weak_operators(t):
    """Compact C² windows. Simpson weights integrate y*w'' without differentiating data."""
    radius=70
    centers=np.arange(radius,len(t)-radius,32)
    operators=np.zeros((4,len(centers),len(t)))
    dt=t[1]-t[0]
    u=np.linspace(-1.,1.,2*radius+1)
    w=(1-u**2)**3
    w2=(-6+36*u*u-30*u**4)/(radius*dt)**2
    simpson=np.ones(len(u))
    simpson[1:-1:2]=4
    simpson[2:-1:2]=2
    simpson*=dt/3
    for m,center in enumerate(centers):
        at=slice(center-radius,center+radius+1)
        operators[:3,m,at]=basis(t[at])*w*simpson*K_TRAIN**2
        operators[3,m,at]=-(w2+NU**2*w)*simpson
    return operators


def fit(data,operators):
    # Shape of products: four weight types, disjoint equations (windows x channels).
    products=(operators@data.T).reshape(4,-1)
    matrix=products[:3].T
    target=products[3]
    theta=np.linalg.lstsq(matrix,target,rcond=None)[0]
    flat=np.array([np.linalg.lstsq(matrix[:,:1],target,rcond=None)[0][0],0.,0.])
    return theta,flat,np.linalg.cond(matrix)


def recover_amplitudes(theta):
    mean=theta[0]
    harmonic=np.linalg.norm(theta[1:])
    if mean-harmonic<=C0_SQUARED:
        return np.nan,np.nan
    total=np.sqrt((mean+harmonic-C0_SQUARED)/LAMBDA)
    diff=np.sqrt((mean-harmonic-C0_SQUARED)/LAMBDA)
    return (total-diff)/2,(total+diff)/2


def main():
    style()
    mean,cosine=coefficients(REFERENCE)
    truth=np.array([mean,cosine,0.])
    train_t=np.arange(8*SAMPLES_PER_BEAT+1)*PERIOD/SAMPLES_PER_BEAT
    hold_t=np.arange(6*SAMPLES_PER_BEAT+1)*PERIOD/SAMPLES_PER_BEAT
    train=propagate(train_t,K_TRAIN,truth,[1.,0.,0.,NU])
    true_hold=propagate(hold_t,K_HOLD,truth,[.8,-.35])[0]
    rms=np.sqrt(np.mean(train**2,axis=1,keepdims=True))
    operators=weak_operators(train_t)
    rng=np.random.default_rng(SEED)
    rows=[]
    table={}
    simulations={}
    for noise in NOISE_LEVELS:
        estimates=[]
        for i in range(REPLICATES if noise else 1):
            sample=train+noise*rms*rng.normal(size=train.shape)
            theta,flat,condition=fit(sample,operators)
            amplitudes=recover_amplitudes(theta)
            rows.append((noise,i,*theta,*amplitudes,condition))
            estimates.append(theta)
            if i==0:
                simulations[noise]=sample,theta,flat
        estimates=np.array(estimates)
        a=np.array([recover_amplitudes(value) for value in estimates])
        table[str(noise)]={
            "replicates":len(estimates),
            "theta_median":np.median(estimates,axis=0).tolist(),
            "theta_q025":np.quantile(estimates,.025,axis=0).tolist(),
            "theta_q975":np.quantile(estimates,.975,axis=0).tolist(),
            "amplitude_small_large_q025":np.quantile(a,.025,axis=0).tolist(),
            "amplitude_small_large_q975":np.quantile(a,.975,axis=0).tolist(),
            "finite_estimates":int(np.sum(np.all(np.isfinite(a),axis=1)))
        }
    chosen=.01
    sample,theta,flat=simulations[chosen]
    pred=propagate(hold_t,K_HOLD,theta,[.8,-.35])[0]
    fixed=propagate(hold_t,K_HOLD,flat,[.8,-.35])[0]
    denom=np.sqrt(np.mean(true_hold**2))
    score=lambda a: float(np.sqrt(np.mean((a-true_hold)**2))/denom)
    summary={
        "noise_model":"Independent Gaussian additive position noise. Each channel's standard deviation is its own noiseless RMS multiplied by the given level.",
        "seed":SEED,"samples_per_beat":SAMPLES_PER_BEAT,"training_beats":8,
        "held_out_beats":6,"kappa_training":K_TRAIN,"kappa_held_out":K_HOLD,
        "initial_channels_y_ydot":[[1.,0.],[0.,NU]],"holdout_initial":[.8,-.35],
        "windows":operators.shape[1],"window_half_width_samples":70,
        "window_center_stride_samples":32,
        "train_channel_count":2,"truth_mean_cos_sin":truth.tolist(),
        "distributions":table,
        "first_one_percent_replicate":{
            "theta_fit":theta.tolist(),"theta_flat_fit":flat.tolist(),
            "amplitudes":list(recover_amplitudes(theta)),
            "condition_number":float(fit(sample,operators)[2]),
            "heldout_normalized_RMSE_harmonic":score(pred),
            "heldout_normalized_RMSE_constant":score(fixed)}
    }
    (DATA/"model_inverse_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    with (DATA/"model_inverse_trials.csv").open("w",newline="") as file:
        writer=csv.writer(file)
        writer.writerow(["noise_RMS_fraction","replicate","C_mean","C_cos","C_sin",
                         "mode_magnitude_small","mode_magnitude_large","design_condition"])
        writer.writerows(rows)
    save_csv(DATA/"model_inverse_training.csv",["t","y_1_truth","y_2_truth","y_1_noise_1pct",
             "y_2_noise_1pct"],[train_t,*train,*sample])
    save_csv(DATA/"model_inverse_heldout.csv",["t","true_y","fit_y","constant_fit_y"],
             [hold_t,true_hold,pred,fixed])

    fig,ax=plt.subplots(1,3,figsize=(9.05,3.0),layout="constrained")
    take=np.arange(0,2*SAMPLES_PER_BEAT+1,3)
    ax[0].scatter(train_t[take]/PERIOD,sample[0,take],color=BLUE,s=4,label="Probe 1")
    ax[0].scatter(train_t[take]/PERIOD,sample[1,take],color=GOLD,s=4,label="Probe 2")
    ax[0].set_title("a   Noisy probe readout")
    ax[0].set(xlabel="Time / carrier beat",ylabel="Real field displacement")
    ax[0].legend(ncol=2,handlelength=1.,fontsize=7)
    # Subtract the true curve to resolve the recovery error at publication scale.
    sample_times=train_t[:SAMPLES_PER_BEAT+1]
    band_rows=np.array([r[2:5] for r in rows if r[0]==chosen])
    residuals=(band_rows-truth)@basis(sample_times)
    lo,hi=np.quantile(residuals,[.025,.975],axis=0)
    ax[1].fill_between(sample_times/PERIOD,lo,hi,color=BLUE,alpha=.24,label="95% over noise draws")
    ax[1].plot(sample_times/PERIOD,np.median(residuals,axis=0),color=BLUE,lw=1.6,label="Median")
    ax[1].axhline(0,color=GRAY,ls=":",lw=.8)
    ax[1].set_title("b   Recovered stiffness")
    ax[1].set(xlabel="Time / carrier beat",ylabel="Fitted C minus generating C")
    ax[1].legend(fontsize=7,loc="upper right")
    ax[1].ticklabel_format(axis="y",style="sci",scilimits=(-2,-2),useMathText=True)
    ax[2].plot(hold_t/PERIOD,true_hold,color=INK,lw=2.2,label="Held-out solution")
    ax[2].plot(hold_t/PERIOD,fixed,color=GOLD,ls=":",lw=1.7,label="Constant fit")
    ax[2].plot(hold_t/PERIOD,pred,color=BLUE,ls="--",lw=1.3,label="Harmonic fit")
    ax[2].set(xlabel="Time / carrier beat",ylabel="Held-out field displacement",xlim=(3.0,5.0),ylim=(-.97,1.23))
    ax[2].set_title("c   A second wavelength")
    ax[2].legend(fontsize=7,loc="upper left",ncol=2,columnspacing=.8,handlelength=1.6)
    for axis in ax: axis.grid(axis="y",alpha=.12)
    fig.savefig(FIG/"model_inverse.png",dpi=240,bbox_inches="tight")
    plt.close(fig)
    assert table["0.05"]["finite_estimates"]==REPLICATES
    assert score(pred)<score(fixed)/4
    assert max(abs(np.array(table["0.0"]["theta_median"])-truth))<1e-4
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
