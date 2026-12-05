"""Bench tests for parity-resolved force calibration. All observations are synthetic."""
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

OUT = Path(__file__).resolve().parent
MASS = np.array([1.3, 0.8])
OMEGA = np.array([1.1, 1.4])
NOISE = 0.003
STATES = [(1, 1), (1, -1), (-1, 1), (-1, -1)]


def coupling_force(x, w, link, quartic, recoil=1.0):
    return np.array([-link*w - recoil*quartic*x*w*w, -link*x - quartic*x*x*w])


def acceleration(t, state, link, quartic, recoil):
    q, v = state[:2], state[2:]
    a = -OMEGA**2*q + coupling_force(*q, link, quartic, recoil)/MASS
    return np.r_[v, a]


def loop_work(link, quartic, recoil):
    corners = np.array([[0.2, 0.3], [1.1, 0.3], [1.1, 0.9], [0.2, 0.9], [0.2, 0.3]])
    total = 0.
    for a, b in zip(corners[:-1], corners[1:]):
        total += (b-a) @ coupling_force(*((a+b)/2), link, quartic, recoil)
    return total


def run():
    rng = np.random.default_rng(42319)
    x, w = 1.1, .65
    fits, samples = [], []
    signs = np.array(STATES)
    for key, link, quartic, recoil in [('bilinear', .18, 0., 1.), ('quartic', 0., .7, 1.),
                                       ('mixed', .18, .7, 1.), ('removed recoil', 0., .7, 0.)]:
        noisy = np.stack([coupling_force(s*x, t*w, link, quartic, recoil)
                          for s,t in STATES])
        noisy += rng.normal(scale=NOISE, size=(4,2))
        for (s,t), force in zip(STATES, noisy):
            samples.append([key,s,t,*force])
        # The measured force is the mass-scaled acceleration after baseline subtraction.
        fx,fw = noisy.T
        px,pw = signs.T
        estimates = np.array([-np.mean(fx*pw)/w, -np.mean(fw*px)/x,
                              -np.mean(fx*px)/(x*w*w), -np.mean(fw*pw)/(x*x*w)])
        exact = np.array([link,link,recoil*quartic,quartic])
        sigmas = NOISE/(2*np.array([w,x,x*w*w,x*x*w]))
        area = (1.1**2-.2**2)*(.9**2-.3**2)/2
        direct = loop_work(link, quartic, recoil)
        assert abs(direct - area*(recoil-1)*quartic) < 2e-15
        fits.append(dict(model=key, estimates=estimates.tolist(), coefficient_truth=exact.tolist(),
                         standard_errors=sigmas.tolist(), rectangular_work=direct))
    with (OUT/'forces.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['model','carrier_sign','probe_sign','carrier_force','probe_force']);writer.writerows(samples)
    ts = np.linspace(0, 12, 601)
    modes = {}
    for label,link,quartic in [('Bilinear',.18,0.),('Quartic',0.,.7)]:
        sol=solve_ivp(acceleration,(0,ts[-1]),[x,0,0,0],t_eval=ts,
                      args=(link,quartic,1.),method='DOP853',rtol=1e-11,atol=1e-12)
        modes[label] = sol.y[1]
    assert np.max(np.abs(modes['Quartic']))==0.
    fig, axes=plt.subplots(1,2,figsize=(9.4,3.15),layout='constrained')
    for (label,y),color in zip(modes.items(),['#236479','#a44854']):
        axes[0].plot(ts,y,lw=1.8,label=label,color=color)
    axes[0].set(xlabel='Time (model units)',ylabel='Probe displacement',title='A  |  Zero probe at release')
    axes[0].legend(frameon=False,fontsize=9)
    for f,marker,color,jitter in zip([fits[2],fits[3]],['o','s'],['#236479','#a44854'],[-.06,.06]):
        axes[1].errorbar(np.arange(4)+jitter,f['estimates'],yerr=2*np.array(f['standard_errors']),fmt=marker,
                         capsize=3,label=f['model'].capitalize(),color=color)
    axes[1].set(xticks=np.arange(4),xticklabels=['$b_X$','$b_W$','$d_X$','$d_W$'],ylabel='Recovered coefficient',
                title='B  |  Four signed force preparations',ylim=(-.09,.82))
    axes[1].legend(frameon=False,fontsize=9)
    for ax in axes:
        ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.14);ax.title.set_fontsize(11)
    fig.savefig(OUT/'parity.png',dpi=185);plt.close(fig)
    result=dict(sample_kind='synthetic force readings',force_noise_sd=NOISE,preparation=[x,w],controls=fits,
                maximum_dark_probe_bilinear=float(np.max(np.abs(modes['Bilinear']))),
                maximum_dark_probe_quartic=0.)
    (OUT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    print('Four control families checked; deleted-recoil loop work',fits[-1]['rectangular_work'])
if __name__=='__main__':
    run()
