"""One-loop response of the two-component midpoint lattice in its rotating frame.

Run from any directory. Numerical units are those of the source oscillator.
Frequencies and wave numbers are Euclidean for the derivative tests.
"""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
DATA, FIG = ROOT/"data", ROOT/"figures"
NU, C0, LAMBDA = 49/40, 1., 1.
POL = 2


class BrillouinGrid:
    def __init__(self, nx, ny, a):
        self.a = a
        self.px = 2*np.pi*np.arange(nx)[:,None]/nx
        self.py = 2*np.pi*np.arange(ny)[None,:]/ny
        self.dx = 2*np.sin(self.px/2)/a
        self.dy = 2*np.sin(self.py/2)/a
        self.mx = np.cos(self.px/2)
        self.lap = self.dx**2+self.dy**2

    def inertia(self, C):
        omega = np.sqrt(NU**2+C*self.lap)
        return POL*np.mean(self.lap**2/omega**5)/(64*self.a**2)

    def static_kernel(self, C, q):
        """Coefficient of <delta R squared> per physical area about R0, hbar=1."""
        a = self.a
        b = 2*np.sqrt(LAMBDA*(C-C0))
        dq = 2*np.sin(q*a/2)/a
        mq = np.cos(q*a/2)
        dshift = 2*np.sin((self.px+q*a)/2)/a
        E = np.sqrt(NU**2+C*self.lap)
        F = np.sqrt(NU**2+C*(dshift**2+self.dy**2))
        vertex_transverse = b*(mq*dshift*self.dx+self.dy**2)
        vertex_parallel = vertex_transverse+b*dq**2
        contact = POL*LAMBDA*((mq*self.dx)**2+self.dy**2+(dq*self.mx)**2)/(4*E)
        bubble = -(vertex_transverse**2+vertex_parallel**2)/(8*E*F*(E+F))
        return np.mean(contact+bubble)/a**2

    def coefficients(self, C, qscale=.035):
        b2 = 4*LAMBDA*(C-C0)
        zt = self.inertia(C)
        zero = self.static_kernel(C,0.)
        def slope(q):
            return (self.static_kernel(C,q)-zero)/(b2*q*q)
        q = qscale/self.a
        coarse, fine = slope(q),slope(q/2)
        zx = (4*fine-coarse)/3
        return zt,zx,zx/(2*C*zt)

    def dynamic_kernel(self,C,frequency):
        E = np.sqrt(NU**2+C*self.lap)
        return -POL*np.mean(self.lap**2/(E*(4*E**2+frequency**2)))/(4*self.a**2)


def static_spectral_check():
    """Compute zero-point energy from the actual site Hessian; no vertices used."""
    nx,ny,a,C = 16,12,1.,4.
    grid = BrillouinGrid(nx,ny,a)
    N = nx*ny
    ids = np.arange(N).reshape(nx,ny)
    identity = np.eye(N)
    ops = []
    for axis in (0,1):
        neighbor = identity[np.roll(ids,-1,axis=axis).ravel()]
        ops.append(((neighbor-identity)/a,(neighbor+identity)/2))
    carrier = np.sqrt((C-C0)/LAMBDA)
    direction = np.cos(2*np.pi*np.arange(nx)/nx)[:,None]*np.ones((1,ny))
    def zero_point(epsilon):
        R = carrier+epsilon*direction.ravel()
        kt = NU**2*identity.copy()
        extra = np.zeros_like(kt)
        for D,M in ops:
            m,d = M@R,D@R
            kt += D.T@((C0+LAMBDA*m*m)[:,None]*D)+M.T@((LAMBDA*d*d)[:,None]*M)
            cross = D.T@((2*LAMBDA*m*d)[:,None]*M)
            extra += cross+cross.T
        return sum(np.sqrt(np.linalg.eigvalsh(h)).sum() for h in (kt,kt+extra))/(2*N*a*a)
    zero = zero_point(0.)
    def curvature(eps):
        return (zero_point(eps)+zero_point(-eps)-2*zero)/(2*eps**2*np.mean(direction**2))
    coarse,fine=curvature(.08),curvature(.04)
    measured=(4*fine-coarse)/3
    predicted=grid.static_kernel(C,2*np.pi/(nx*a))
    return dict(nx=nx,ny=ny,amplitudes=[.08,.04],kernel=predicted,
                spectral_estimates=[coarse,fine],extrapolated=measured,
                relative_error=abs(measured/predicted-1))


def temporal_spectral_check():
    """Exact piecewise-constant Euclidean transfers, converged to periodic C(t)."""
    nx, ny, a, C, freq = 16,12,1.,4.,2.45
    grid=BrillouinGrid(nx,ny,a)
    period=2*np.pi/freq
    lap=grid.lap.ravel()
    flat=POL*np.sqrt(NU**2+C*lap).mean()/(2*a*a)
    def per_volume(eps,steps):
        dtime=period/steps
        M=np.tile(np.eye(2),(len(lap),1,1))
        for step in range(steps):
            c=C+eps*np.cos(freq*(step+.5)*dtime)
            E=np.sqrt(NU**2+c*lap)
            sh=np.sinh(E*dtime); ch=np.cosh(E*dtime)
            P=np.stack([ch,sh/E,sh*E,ch],axis=-1).reshape(-1,2,2)
            M=P@M
        mu=np.arccosh(np.trace(M,axis1=1,axis2=2)/2)/period
        return POL*mu.mean()/(2*a*a)
    def compute(n):
        def get(e): return (per_volume(e,n)-flat)/(.5*e*e)
        return (4*get(.04)-get(.08))/3
    coarse,fine=compute(128),compute(256)
    measured=(4*fine-coarse)/3
    expected=grid.dynamic_kernel(C,freq)
    return dict(nx=nx,ny=ny,Euclidean_frequency=freq,steps=[128,256],
                kernel=expected,transfer_estimates=[coarse,fine],extrapolated=measured,
                relative_error=abs(measured/expected-1))


def homogeneous_loop(nx,hbar,times,squeeze=0., circular=False):
    """Mean + fluctuation-mode equations; complex normalized mode via f,g."""
    p=2*np.pi*np.arange(nx)/nx
    lap=(4*np.sin(p[:,None]/2)**2+4*np.sin(p[None,:]/2)**2).ravel()
    # Square-lattice symmetry. Binning after rounding merges equivalent values.
    rounded,count=np.unique(np.round(lap,13),return_counts=True)
    weight=count/nx**2
    k2=rounded
    init_position=np.array([1.7,0.])
    init_velocity=np.array([0.,1.1+(31/40)*1.7])
    w=np.sqrt(NU**2+(C0+LAMBDA*np.dot(init_position,init_position))*k2)
    # A real squeeze of both polarizations in a specified band keeps occupations
    # the same for signs +r and -r, while interchanging the measured quadratures.
    active = (k2>=1.5)&(k2<=2.5)
    stretch = np.exp(squeeze*active)
    f=stretch/np.sqrt(2*w); fd=-1j*np.sqrt(w/2)/stretch
    if circular:
        load0=POL*LAMBDA*hbar*np.dot(weight,k2*f*f)
        init_velocity=np.array([0.,init_position[0]*np.sqrt(NU**2+load0)])
    state=np.r_[init_position,init_velocity,f,f*0,fd.real,fd.imag]
    def unpack(y):
        return y[:2],y[2:4],np.split(y[4:],4)
    def rhs(t,y):
        pos,vel,(re,im,pr,pi)=unpack(y)
        amp2=re*re+im*im
        load=POL*hbar*LAMBDA*np.dot(weight,k2*amp2)
        omega2=NU**2+(C0+LAMBDA*np.dot(pos,pos))*k2
        return np.r_[vel,-(NU**2+load)*pos,pr,pi,-omega2*re,-omega2*im]
    out=solve_ivp(rhs,[times[0],times[-1]],state,t_eval=times,
                  method="DOP853",rtol=4e-11,atol=4e-13)
    if not out.success: raise RuntimeError(out.message)
    pos,vel,(re,im,pr,pi)=unpack(out.y)
    C=C0+LAMBDA*np.sum(pos**2,axis=0)
    mod2=re*re+im*im
    load=POL*hbar*LAMBDA*((weight*k2)@mod2)
    freq2=NU**2+k2[:,None]*C[None,:]
    carrier_energy=.5*np.sum(vel**2+NU**2*pos**2,axis=0)
    vacuum_energy=.5*POL*hbar*(weight@(pr*pr+pi*pi+freq2*mod2))
    H=carrier_energy+vacuum_energy
    # Classical reference uses closed-form propagation at exactly the same launch.
    exact=init_position[:,None]*np.cos(NU*times)+init_velocity[:,None]*np.sin(NU*times)/NU
    c_ref=C0+LAMBDA*np.sum(exact**2,axis=0)
    wronskian=2*(im*pr-re*pi)
    J=pos[0]*vel[1]-pos[1]*vel[0]
    i=1
    approximate_acc=(C[i+1]-2*C[i]+C[i-1])/(times[1]-times[0])**2
    return [C,load,carrier_energy,vacuum_energy],dict(nx=nx,hbar=hbar,
        load_initial=load[0],curvature_acceleration_shift_initial=-2*LAMBDA*np.sum(init_position**2)*load[0],
        max_stiffness_departure=np.max(abs(C-c_ref)),final_stiffness_departure=C[-1]-c_ref[-1],
        squeezed_mode_count=int(np.sum(count[active])) if squeeze else 0,squeeze=squeeze,energy_initial=H[0],
        fluctuation_energy_initial=vacuum_energy[0],max_C_excursion_from_launch=np.max(abs(C-C[0])),
        relative_energy_drift=np.max(abs(H/H[0]-1)),
        max_wronskian_error=np.max(abs(wronskian-1)),max_angular_momentum_drift=np.max(abs(J-J[0])),
        approximate_C_second_derivative_first_step=approximate_acc)


def main():
    DATA.mkdir(exist_ok=True,parents=True);FIG.mkdir(exist_ok=True,parents=True)
    coefficients=[]
    for a in (.5,1.,2.):
        grid=BrillouinGrid(96,96,a)
        for C in np.unique(np.r_[np.linspace(1.15,8.,48),1.25,2.,4.,8.]):
            zt,zx,ratio=grid.coefficients(C)
            coefficients.append([a,C,zt,zx,ratio,C*C*zt])
    cases={}
    fine=BrillouinGrid(192,192,1.)
    for C in (1.25,2.,4.,8.):
        zt,zx,ratio=fine.coefficients(C,.02)
        cases[str(C)]=dict(Z_tau=zt,Z_x=zx,EH_ratio=ratio,C_squared_Z_tau=C*C*zt)
    crossing=brentq(lambda C:fine.coefficients(C)[2]-1,1.25,2.)
    t=np.linspace(0,8*np.pi/NU,2049)
    trajectories={};checks=[]
    for nx,hbar in ((16,0.),(16,.001),(16,.002),(16,.01),(24,.01)):
        vals,check=homogeneous_loop(nx,hbar,t)
        checks.append(check)
        if nx==16: trajectories[hbar]=vals
    circular_vals,circular_check=homogeneous_loop(16,.01,t,circular=True)
    assert circular_check['max_C_excursion_from_launch']<1e-8
    paired={}
    short_t=t[:257]
    paired_trace={}
    for r in (-.5,.5):
        vals,info=homogeneous_loop(16,.01,short_t,squeeze=r)
        paired[str(r)]=info
        paired_trace[r]=vals
    contrast=paired['0.5']['curvature_acceleration_shift_initial']-paired['-0.5']['curvature_acceleration_shift_initial']
    ricci_contrast=2*contrast/(C0+1.7**2)**3
    assert abs(paired['0.5']['energy_initial']-paired['-0.5']['energy_initial'])<1e-13
    axis=2*np.pi*np.arange(16)/16
    pair_lap=4*np.sin(axis[:,None]/2)**2+4*np.sin(axis[None,:]/2)**2
    mask=(pair_lap>=1.5)&(pair_lap<=2.5)
    pair_E=np.sqrt(NU**2+(C0+LAMBDA*1.7**2)*pair_lap)
    analytic=-2*LAMBDA**2*1.7**2*POL*.01*np.mean(mask*pair_lap*np.sinh(1.)/pair_E)
    assert contrast<0 and abs(contrast-analytic)<1e-12
    # A forward fourth-order acceleration stencil checks the signed split directly
    # from the measured stiffness samples at positive times.
    weights=np.array([45.,-154.,214.,-156.,61.,-10.])/12
    dC=paired_trace[.5][0]-paired_trace[-.5][0]
    measured=np.dot(weights,dC[:6])/(short_t[1]-short_t[0])**2
    assert abs(measured/contrast-1)<1e-4
    with (DATA/'induced_paired.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['time','C_positive_squeeze','C_negative_squeeze','difference'])
        writer.writerows(zip(short_t,paired_trace[.5][0],paired_trace[-.5][0],dC))
    paxis=2*np.pi*np.arange(16)/16
    lap=(4*np.sin(paxis[:,None]/2)**2+4*np.sin(paxis[None,:]/2)**2).ravel()
    def adiabatic(t,y):
        C=C0+LAMBDA*(y[:2]@y[:2])
        load=.01*LAMBDA*POL*np.mean(lap/(2*np.sqrt(NU**2+C*lap)))
        return np.r_[y[2:],-(NU**2+load)*y[:2]]
    ad=solve_ivp(adiabatic,[t[0],t[-1]],[1.7,0.,0.,1.1+(31/40)*1.7],t_eval=t,
                 rtol=4e-11,atol=4e-13,method='DOP853')
    assert ad.success
    C_ad=C0+LAMBDA*np.sum(ad.y[:2]**2,axis=0)
    Cdyn=trajectories[.01][0]
    initial_load=checks[-2]['load_initial']
    calibrated=np.sqrt(NU**2+initial_load)
    C_match=C0+LAMBDA*((1.7*np.cos(calibrated*t))**2+((1.1+31*1.7/40)/calibrated*np.sin(calibrated*t))**2)
    calibration_controls=dict(max_abs_exact_minus_static_matched_load=float(np.max(abs(Cdyn-C_match))),
                              max_abs_exact_minus_adiabatic_zero_point=float(np.max(abs(Cdyn-C_ad))),
                              circular_carrier=circular_check)
    st=static_spectral_check();tm=temporal_spectral_check()
    max_refinement=max(abs(BrillouinGrid(96,96,1.).coefficients(C)[2]-cases[str(C)]["EH_ratio"])
                       for C in (1.25,2.,4.,8.))
    result=dict(onsite_frequency=NU,area_units="per physical lattice area",polarizations=POL,
                microscopic_spacing_reference=1.,one_loop_hbar_for_coefficients=1.,
                stiffness_cases=cases,accidental_ratio_crossing=crossing,
                ratio_change_doubled_grid_and_smaller_q_step=max_refinement,
                direct_static_check=st,direct_temporal_check=tm,
                real_time_initial_state="Instantaneous co-rotating oscillator vacuum and original classical mean launch.",
                real_time_duration_in_radial_beats=8,real_time_tests=checks,
                instantaneous_controls=calibration_controls,paired_squeezes=paired,
                equal_energy_pair=dict(C_ddot_difference=contrast,ricci_difference=ricci_contrast,
                                     finite_difference_C_ddot_difference=measured))
    assert st["relative_error"]<5e-6 and tm["relative_error"]<1e-6
    assert max_refinement<1e-6 and abs(cases['4.0']['EH_ratio']-.35469)<1e-4
    assert max(c["relative_energy_drift"] for c in checks)<5e-8
    assert checks[0]["max_stiffness_departure"]<1e-8
    assert abs(checks[-1]["max_stiffness_departure"]-checks[-2]["max_stiffness_departure"])<1e-4
    (DATA/'induced_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    with (DATA/'induced_coefficients.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['spacing','C','Z_tau','Z_x','EH_ratio','C_squared_Z_tau'])
        writer.writerows(coefficients)
    with (DATA/'induced_trajectory.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['time','hbar','C','loop_load','carrier_energy','fluctuation_energy'])
        for h,series in trajectories.items():
            writer.writerows(zip(t,np.full_like(t,h),*series))
    fig,axes=plt.subplots(1,3,figsize=(11,3.35),layout='constrained')
    data=np.array(coefficients)
    for a,color in zip((.5,1.,2.),('#39799b','#105065','#bb6237')):
        v=data[data[:,0]==a]
        axes[0].plot(v[:,1],v[:,4],label=f'a = {a:g}',color=color,lw=1.8)
        axes[1].plot(v[:,1],v[:,5]/np.interp(4,v[:,1],v[:,5]),color=color,lw=1.8)
    axes[0].axhline(1,ls='--',color='0.4',lw=1)
    axes[1].axhline(1,ls='--',color='0.4',lw=1)
    axes[0].set(xlabel='Background stiffness  C',ylabel='Spatial / temporal ratio  Zₓ / (2CZτ)')
    axes[1].set(xlabel='Background stiffness  C',ylabel='C²Zτ  relative to its value at C = 4')
    axes[0].legend(frameon=False,fontsize=8)
    axes[2].plot(t*NU/np.pi,trajectories[.01][0]-trajectories[0.][0],color='#105065',label='ℏ = 0.01')
    axes[2].plot(t*NU/np.pi,trajectories[.002][0]-trajectories[0.][0],color='#bb6237',label='ℏ = 0.002')
    axes[2].set(xlabel='Elapsed carrier beats',ylabel='Stiffness change from classical solution')
    axes[2].legend(frameon=False,fontsize=8)
    for ax,title in zip(axes,['A   Directional response','B   Test of a constant coupling','C   Vacuum backreaction']):
        ax.set_title(title,loc='left',fontsize=10,fontweight='bold')
        ax.grid(alpha=.18)
    fig.savefig(FIG/'induced_response.png',dpi=230,bbox_inches='tight')
    plt.close(fig)
    fig2,ax=plt.subplots(1,2,figsize=(8.5,3.2),layout='constrained')
    ax[0].plot(t*NU/np.pi,Cdyn-C_match,color='#105065',label='One calibrated constant')
    ax[0].plot(t*NU/np.pi,Cdyn-C_ad,color='#bb6237',label='Instantaneous vacuum')
    ax[0].set(title='A   Residual after calibration',xlabel='Carrier beats',
              ylabel='Dynamic C minus control C')
    ax[0].legend(frameon=False,fontsize=8)
    ax[1].plot(short_t*NU/np.pi,dC,color='#105065',label='Paired integrations')
    local=short_t<=.18
    ax[1].plot(short_t[local]*NU/np.pi,.5*contrast*short_t[local]**2,'--',color='#bb6237',
               label='Initial acceleration prediction')
    ax[1].set(title='B   Equal-energy squeezed preparations',xlabel='Carrier beats',
              ylabel='C(+r) minus C(−r)')
    ax[1].legend(frameon=False,fontsize=8)
    for axis in ax: axis.grid(alpha=.18)
    fig2.savefig(FIG/'induced_paired.png',dpi=230,bbox_inches='tight')
    plt.close(fig2)
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    main()
