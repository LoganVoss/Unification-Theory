"""Independent synthetic checks of the information, field and wave dictionaries."""
import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import quad
from scipy.linalg import expm

OUT=Path(__file__).resolve().parent

def gaussian(q,u,v):
    return (v/np.pi)**.25*np.exp(-(v-1j*u)*q*q/2)

def matrix(u,v):
    return np.array([[1,u],[u,u*u+v*v]])/v

def solve():
    rng=np.random.default_rng(283941)
    errors=[]
    for _ in range(24):
        u,v=rng.normal(),rng.uniform(.55,2)
        a,b=rng.normal(),rng.uniform(.55,2)
        integrand=lambda q: np.conj(gaussian(q,u,v))*gaussian(q,a,b)
        overlap=quad(lambda q: integrand(q).real,-12,12,epsabs=1e-11)[0]+1j*quad(lambda q: integrand(q).imag,-12,12,epsabs=1e-11)[0]
        errors.append(abs(abs(overlap)**2-2/np.sqrt(np.linalg.det(matrix(u,v)+matrix(a,b)))))
    e,b=rng.uniform(-1.1,1.1,size=(2,400)); I=2*(b*b-e*e); J=-4*e*b
    # Polynomial test theory L = -I/4 + .07 I^2 + .025 IJ + .04 J^2 + theta J.
    p=-.25+.14*I+.025*J
    c=-I/4+.07*I*I-.04*J*J
    ks=-(c+4*e*e*p)/2;kl=-(c-4*b*b*p)/2
    d=e*e+b*b
    pi=(kl-ks)/(2*d);ci=-2*(b*b*ks+e*e*kl)/d
    probe=np.column_stack((np.ones_like(I),I,J))
    coeff=np.linalg.lstsq(probe,pi,rcond=None)[0]
    # Two-boson operator lives on the full symmetric two-particle space, including |11>.
    mu=[]; ab=.43; alpha=.7; pstate=.62; zeta=.42-.35j
    z=np.sqrt(2)*ab*np.array([[0,1,0],[1,0,1],[0,1,0]])
    for th in np.arange(4)*np.pi/2:
        r=np.zeros((3,3),complex);r[0,0]=pstate;r[2,2]=1-pstate;r[2,0]=zeta*np.exp(1j*th)/2;r[0,2]=np.conj(r[2,0])
        mu.append(float(np.trace(r@z@z).real-np.trace(r@z).real**2))
    mean_x=-alpha*(2*pstate-1)
    mean_y=+alpha*(2*pstate-1)
    pop_from_means=(1+(mean_y-mean_x)/(2*alpha))/2
    assert abs(pop_from_means-pstate)<1e-15
    coherence=(mu[0]-mu[2]+1j*(mu[3]-mu[1]))/(4*ab**2)
    v=np.linspace(0,2*np.pi,301)
    # Constant tidal oscillators; compare the full ray endpoint and the continued ground-state phase.
    phases,returns=[],[]
    for m in (1,2):
        h=np.array([[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-m*m,0,0]])
        returns.append(float(np.max(abs(expm(h*2*np.pi)-np.eye(4)))))
        phases.append(np.exp(-1j*(1+m)*v/2))
    gamma,eps=.73,.29
    e1,e2=np.cos(v),np.sin(v)
    radii=gamma*(e1**2+e2**2)
    dx=gamma*((e1+eps)**2+e2**2)-gamma*((e1-eps)**2+e2**2)
    dy=gamma*(e1**2+(e2+eps)**2)-gamma*(e1**2+(e2-eps)**2)
    tol=2e-10
    out=dict(gaussian_fidelity_max_abs=max(errors),product_constitutive_inverse_max_abs=float(max(np.max(abs(pi-p)),np.max(abs(ci-c)))),
             action_I_gradient_fit=coeff.tolist(),tomography_points=len(I),quantum_population_abs_error=abs(pop_from_means-pstate),quantum_coherence_abs_error=abs(coherence-zeta),
             ray_return_max_abs=returns,metaplectic_end_sign=[int(np.rint(w[-1].real)) for w in phases],
             active_polarization_max_abs=float(np.max(np.abs(np.array([dx,dy])/(4*gamma*eps)-[e1,e2]))))
    assert max(out['gaussian_fidelity_max_abs'],out['product_constitutive_inverse_max_abs'],out['quantum_coherence_abs_error'],
               max(returns),out['active_polarization_max_abs']) < tol
    assert out['metaplectic_end_sign']==[1,-1]
    (OUT/'results.json').write_text(json.dumps(out,indent=2)+'\n')
    fig,axs=plt.subplots(1,2,figsize=(9.5,3.05),layout='constrained')
    for y,label,color in [(radii,'Passive curvature','#66605c'),(dx,'Signed horizontal reference','#226479'),(dy,'Signed vertical reference','#984456')]:
        axs[0].plot(v/(2*np.pi),y,lw=1.9,label=label,color=color)
    axs[0].set(xlabel='Polarization angle / 2π',ylabel='Curvature response',title='A  |  Reading a rotating field')
    for m,phase,color in zip([1,2],phases,['#226479','#984456']):
        axs[1].plot(v/(2*np.pi),phase.real,lw=1.8,color=color,label=f'Frequency ratio 1 : {m}')
    axs[1].set(xlabel='Fraction of ray return time',ylabel='Real ground-state phase factor',title='B  |  Identical ray endpoint')
    for ax in axs:
        ax.spines[['right','top']].set_visible(False);ax.legend(frameon=False,fontsize=8);ax.grid(axis='y',alpha=.14);ax.title.set_fontsize(11)
    fig.savefig(OUT/'observations.png',dpi=190);plt.close(fig)
    print(out)
if __name__=='__main__':
    solve()
