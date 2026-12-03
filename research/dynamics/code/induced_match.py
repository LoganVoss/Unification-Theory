"""Match two pure Gaussian preparations in the full quartic Hamiltonian.

The energy and initial Ehrenfest acceleration refer to the exact microscopic
Hamiltonian. The metric observable in the test is defined from the mean carrier.
"""
import itertools
import json
from pathlib import Path
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
N=16
NU=49/40
HBAR=.01
R=1.7
SPEED=1.1+31*R/40
C=1+R*R
p=2*np.pi*np.arange(N)/N
DX=4*np.sin(p[:,None]/2)**2
DY=4*np.sin(p[None,:]/2)**2
K2=DX+DY
FREQ=np.sqrt(NU**2+C*K2)
LOW=(K2>=.25)&(K2<=2.2)
HIGH=(K2>=5.5)&(K2<=8.1)
SQUEEZE=.5*(LOW|HIGH)
NCOMP=2


def coordinates(low_cos,high_cos):
    cos=low_cos*LOW+high_cos*HIGH
    sinh=np.sinh(2*SQUEEZE)
    cosh=np.cosh(2*SQUEEZE)
    var_q=HBAR*(cosh+cos*sinh)/(2*FREQ)
    var_p=HBAR*FREQ*(cosh-cos*sinh)/2
    cov_qp=HBAR*np.sqrt(1-cos*cos)*sinh/2
    return var_q,var_p,cov_qp


def energy_and_force(low_cos,high_cos):
    v,p,cov=coordinates(low_cos,high_cos)
    purity=np.max(abs(v*p-cov**2-(HBAR/2)**2))
    occupation=(p/FREQ+FREQ*v)/(2*HBAR)-.5
    mean_energy=.5*(SPEED**2+NU**2*R**2)
    quadratic=NCOMP*.5*np.mean(p+FREQ**2*v)
    # Translational and reflection symmetry makes midpoint and difference
    # fluctuations uncorrelated. For this Gaussian they are independent.
    quartic=0.; grad_variance=0.
    for d2 in (DX,DY):
        m2=1-d2/4
        v_m=np.mean(m2*v)
        v_d=np.mean(d2*v)
        quartic+=.5*NCOMP**2*v_m*v_d
        grad_variance+=NCOMP*v_d
    c_accel=2*(SPEED**2-(NU**2+grad_variance)*R**2)
    # Short-time retarded moment in the square-symmetric launch, a=lambda=1.
    nearest_covariance=np.mean((1-DX/2)*v)
    moment_slope=C+NCOMP*nearest_covariance
    moment_gap=NU**2+grad_variance
    return dict(low_cos=low_cos,high_cos=high_cos,classical_energy=mean_energy,
                quadratic_fluctuation_energy=quadratic,quartic_fluctuation_energy=quartic,
                full_energy=mean_energy+quadratic+quartic,gradient_variance=grad_variance,
                C_mean_ddot=c_accel,R_mean=2*c_accel/C**3,
                retarded_moment_intercept=moment_gap,retarded_moment_slope=moment_slope,
                purity_determinant_error=purity,max_harmonic_occupation_error=float(
                    np.max(abs(occupation-np.sinh(SQUEEZE)**2))))


def quadrature(low_cos,high_cos):
    """Independent Gaussian integration of the unsplit edge energy and force."""
    v,p,_=coordinates(low_cos,high_cos)
    variance=float(v.mean())
    energy=.5*(SPEED**2+NCOMP*p.mean()+NU**2*(R**2+NCOMP*variance))
    acceleration=-NU**2*R
    nodes,weights=hermgauss(3)
    rows=list(itertools.product(range(3),repeat=4))
    for d2 in (DX,DY):
        sm=np.sqrt(2*np.mean(v*(1-d2/4)))
        sd=np.sqrt(2*np.mean(v*d2))
        for inds in rows:
            i,j,k,l=inds
            prob=np.prod(weights[list(inds)])/np.pi**2
            mx,my=R+sm*nodes[i],sm*nodes[j]
            dx,dy=sd*nodes[k],sd*nodes[l]
            delta=dx**2+dy**2
            energy+=prob*.5*(1+mx**2+my**2)*delta
            acceleration-=prob*mx*delta
    return dict(energy=energy,C_mean_ddot=2*(SPEED**2+R*acceleration))


def displaced_energy_check(low_cos,high_cos):
    """Measure the quadratic energy response to a normalized sinusoidal shift.

    This differentiates the unexpanded, Gaussian-integrated microscopic
    potential. Richardson cancellation is exact for the quartic polynomial.
    """
    v=coordinates(low_cos,high_cos)[0]
    point,weight=hermgauss(3)
    inds=np.array(list(itertools.product(range(3),repeat=4)))
    sample=point[inds]
    w=np.prod(weight[inds],axis=1)/np.pi**2
    grid=np.indices((N,N))
    curvatures=[]
    for nx,ny in [(0,0),(1,0),(0,3),(3,1),(2,6),(8,8)]:
        wave=np.cos(2*np.pi*(nx*grid[0]+ny*grid[1])/N)
        wave/=np.sqrt(np.mean(wave**2))
        def potential(h):
            total=.5*NU**2*np.mean((R+h*wave)**2)
            for axis,d2 in enumerate((DX,DY)):
                next_wave=np.roll(wave,-1,axis=axis)
                shift_m=.5*(wave+next_wave).ravel()
                shift_d=(next_wave-wave).ravel()
                qm=np.sqrt(2*np.mean(v*(1-d2/4)))
                qd=np.sqrt(2*np.mean(v*d2))
                mx=R+qm*sample[:,[0]]+h*shift_m
                my=qm*sample[:,[1]]
                dx=qd*sample[:,[2]]+h*shift_d
                dy=qd*sample[:,[3]]
                total+=.5*np.dot(w,np.mean((1+mx**2+my**2)*(dx**2+dy**2),axis=1))
            return total
        base=potential(0.)
        def difference(h):
            return (potential(h)-2*base+potential(-h))/h**2
        measured=(4*difference(.125)-difference(.25))/3
        curvatures.append((float(K2[nx,ny]),float(measured)))
    k2,values=np.transpose(curvatures)
    slope,intercept=np.polyfit(k2,values,1)
    return dict(kappa_squared=k2.tolist(),measured_moments=values.tolist(),
                fitted_intercept=float(intercept),fitted_slope=float(slope),
                max_fit_residual=float(np.max(abs(values-(intercept+slope*k2)))))


def main():
    first=energy_and_force(0.,0.)
    def match(high):
        return energy_and_force(.5,high)['quartic_fluctuation_energy']-first['quartic_fluctuation_energy']
    bracket=(match(-1.),match(0.))
    assert bracket[0]*bracket[1]<0
    root=brentq(match,-1.,0.,xtol=2e-15)
    second=energy_and_force(.5,root)
    contrasts={k:second[k]-first[k] for k in
               ('full_energy','quadratic_fluctuation_energy','quartic_fluctuation_energy',
                'gradient_variance','C_mean_ddot','R_mean','retarded_moment_intercept','retarded_moment_slope')}
    gh1,gh2=quadrature(0.,0.),quadrature(.5,root)
    disp1,disp2=displaced_energy_check(0.,0.),displaced_energy_check(.5,root)
    result=dict(sites=[N,N],polarizations=2,spacing=1.,hbar=HBAR,
                onsite_frequency=NU,mean_launch=[R,0.,0.,SPEED],C_mean=C,
                C_mean_dot=0.,squeeze_magnitude_in_selected_bands=.5,
                low_band_kappa_squared=[.25,2.2],high_band_kappa_squared=[5.5,8.1],
                momenta_per_polarization=[int(LOW.sum()),int(HIGH.sum())],
                occupation_in_bands=float(np.sinh(.5)**2),high_cosine_root_bracket=[-1.,0.],
                quartic_energy_differences_at_bracket=bracket,state_A=first,state_B=second,
                exact_initial_contrasts_B_minus_A=contrasts,
                gauss_hermite_unsplit_edge_checks=dict(state_A=gh1,state_B=gh2),
                displaced_potential_moment_checks=dict(state_A=disp1,state_B=disp2))
    for state,gh in [(first,gh1),(second,gh2)]:
        assert state['purity_determinant_error']<1e-17
        assert state['max_harmonic_occupation_error']<1e-12
        assert abs(state['full_energy']-gh['energy'])<1e-12
        assert abs(state['C_mean_ddot']-gh['C_mean_ddot'])<1e-12
    for state,measure in [(first,disp1),(second,disp2)]:
        assert abs(measure['fitted_slope']-state['retarded_moment_slope'])<2e-11
        assert abs(measure['fitted_intercept']-state['retarded_moment_intercept'])<2e-11
        assert measure['max_fit_residual']<2e-11
    assert abs(contrasts['full_energy'])<1e-13 and contrasts['C_mean_ddot']>.009
    (ROOT/'data').mkdir(exist_ok=True)
    (ROOT/'data/induced_exact_pair.json').write_text(json.dumps(result,indent=2)+'\n')
    fig,axes=plt.subplots(1,3,figsize=(10.8,3.0),layout='constrained')
    order=np.argsort(K2.ravel())
    vA=coordinates(0.,0.)[0]
    vB=coordinates(.5,root)[0]
    axes[0].scatter(K2.ravel()[order],(vB/vA).ravel()[order],s=9,color='#085779')
    axes[0].axhline(1,color='#888888',lw=.7)
    axes[0].set(xlabel='Lattice wavenumber squared',ylabel='Position variance  B / A',title='A   Equal mode occupations')
    phases=np.linspace(-1,0,121)
    records=[energy_and_force(.5,k) for k in phases]
    energy_res=[1e6*(k['quartic_fluctuation_energy']-first['quartic_fluctuation_energy']) for k in records]
    accel_res=[k['C_mean_ddot']-first['C_mean_ddot'] for k in records]
    axes[1].plot(phases,energy_res,color='#085779',lw=2)
    axes[1].axhline(0,color='#888888',lw=.8)
    axes[1].axvline(root,color='#ad552a',ls=':',lw=1)
    axes[1].scatter([root],[0.],color='#ad552a',zorder=3)
    axes[1].set(xlabel='High-band squeeze phase cosine',ylabel='Energy shift per site  × 10⁶',
                title='B   Matching full energy')
    axes[2].plot(phases,accel_res,color='#085779',lw=2)
    axes[2].axvline(root,color='#ad552a',ls=':',lw=1)
    axes[2].scatter([root],[contrasts['C_mean_ddot']],color='#ad552a',zorder=3)
    axes[2].annotate('+0.00980',(root,contrasts['C_mean_ddot']),xytext=(7,7),textcoords='offset points',
                    color='#a04b26',fontsize=9)
    axes[2].axhline(0,color='#888888',lw=.8)
    axes[2].set(xlabel='High-band squeeze phase cosine',ylabel='Mean stiffness acceleration  B − A',
                title='C   Distinct response at the match')
    for axis in axes: axis.grid(alpha=.15)
    (ROOT/'figures').mkdir(exist_ok=True)
    fig.savefig(ROOT/'figures/induced_exact_pair.png',dpi=220,bbox_inches='tight')
    plt.close(fig)
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
