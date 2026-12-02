"""A permutation-invariant finite network whose links are set by carrier states."""
from pathlib import Path
import csv
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse.csgraph import connected_components
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

ROOT = Path(__file__).resolve().parents[1]
N = 49
A, B = 90/49, -67/490
OMEGA, K = 31/20, 9/10
S = 49/20
PERIOD = 2*np.pi/S
PHASE = np.exp(2j*np.pi*np.arange(N)/N)
I, J = np.triu_indices(N, 1)
DELTAS = np.arange(1, (N-1)//2+1)
BLUE, RED, TEAL = '#07588d', '#b74e32', '#007a79'


def carrier(t):
    return A*np.exp(.45j*t) + B*np.exp(-2j*t)


def weight(squared_distance, cutoff):
    """Quintic smoothstep in squared distance; derivative is with respect to it."""
    width = (1-.9**2)*cutoff**2
    t = np.clip((cutoff**2-squared_distance)/width, 0., 1.)
    return t**3*(10+t*(6*t-15)), -30*t**2*(1-t)**2/width


def shell_weights(t, cutoff):
    d = 2*abs(carrier(t))*np.sin(np.pi*DELTAS/N)
    return weight(d**2, cutoff)[0]


def laplacian(z, cutoff):
    weights = weight(abs(z[:,None]-z[None,:])**2, cutoff)[0]
    np.fill_diagonal(weights, 0)
    return np.diag(weights.sum(axis=1))-weights


def spectrum(w):
    angles = np.pi*np.outer(np.arange(N), DELTAS)/N
    return 4*np.sin(angles)**2 @ w


def equations(t, state, cutoff):
    x, y, vx, vy, probe, speed = state.reshape(6,N)
    dx, dy, difference = x[I]-x[J], y[I]-y[J], probe[I]-probe[J]
    w, dw = weight(dx**2+dy**2, cutoff)
    def gather(pair_values):
        return np.bincount(I,pair_values,minlength=N)-np.bincount(J,pair_values,minlength=N)
    factor = -dw*difference**2
    return np.concatenate([vx,vy,-K*x+OMEGA*vy+gather(factor*dx),
                           -K*y-OMEGA*vx+gather(factor*dy),speed,gather(-w*difference)])


def energy(state, cutoff):
    x,y,vx,vy,p,v = state.reshape(6,N)
    w,_ = weight((x[I]-x[J])**2+(y[I]-y[J])**2,cutoff)
    return .5*(sum(vx**2+vy**2+K*(x**2+y**2)+v**2)+sum(w*(p[I]-p[J])**2))


def nonlinear_check():
    z, v = 1.7*PHASE, 1.1j*PHASE
    p = np.zeros(N)
    p[0] = .08
    init = np.r_[z.real,z.imag,v.real,v.imag,p,p*0]
    ts = np.linspace(0,2*PERIOD,181)
    def integrate(eps):
        return solve_ivp(equations,[0,ts[-1]],init,args=(.47,),method='DOP853',
                         rtol=eps,atol=.01*eps,t_eval=ts)
    base, fine = integrate(1e-9), integrate(1e-11)
    assert base.success and fine.success
    values = np.array([energy(y,.47) for y in fine.y.T])
    actual = fine.y[:N]+1j*fine.y[N:2*N]
    return dict(relative_energy_drift=float(max(abs(values-values[0]))/values[0]),
                max_state_change_refined=float(np.max(abs(base.y-fine.y))),
                max_carrier_departure=float(np.max(abs(actual-PHASE[:,None]*carrier(ts)))),
                launch_probe_amplitude=.08,beats=2)


def main():
    rows = []
    summary = {}
    ts = np.linspace(0,PERIOD,481)
    perm = np.random.default_rng(49).permutation(N)
    fig = plt.figure(figsize=(8.5,4.8),layout='constrained')
    grid = fig.add_gridspec(2,4,height_ratios=[1.05,1])
    for idx,cutoff in enumerate((.47,.235)):
        m = 2-idx
        rho = cutoff/(2*np.sin(np.pi*m/N))
        cos_threshold = (rho**2-A*A-B*B)/(2*A*B)
        active_fraction = np.arccos(cos_threshold)/np.pi
        gap = []
        worst = 0
        counts = []
        for n,t in enumerate(ts):
            w = shell_weights(t,cutoff)
            e = spectrum(w)
            if n%12==0:
                L = laplacian((PHASE*carrier(t))[perm],cutoff)
                worst = max(worst,np.max(abs(np.linalg.eigvalsh(L)-np.sort(e))))
                counts.append(int(connected_components(L!=0,directed=False)[0]))
            gap.append(e[1])
            rows.append([cutoff,t/PERIOD,*w[:2],2*np.count_nonzero(w),e[1]])
        summary[str(cutoff)]=dict(switched_shell=m,critical_radius=float(rho),
            active_fraction=float(active_fraction),component_counts=sorted(set(counts)),
            max_spectrum_error=float(worst),first_harmonic_gap_range=[min(gap),max(gap)])
        assert worst < 1e-11
        ax=fig.add_subplot(grid[1,idx*2:idx*2+2])
        ax.plot(ts/PERIOD,gap,color=BLUE if idx==0 else RED,lw=2)
        ax.set(xlabel='Carrier beat fraction',ylabel='First harmonic eigenvalue',
               title=f'Cutoff {cutoff}   ·   positive-link duty {active_fraction:.1%}')
        ax.grid(alpha=.18)
        for h,phase in enumerate((0.,.5)):
            ax=fig.add_subplot(grid[0,2*idx+h]);z=PHASE*carrier(phase*PERIOD)
            # Relative distances alone determine every edge. Layout shows internal states.
            w=weight(abs(z[I]-z[J])**2,cutoff)[0]
            pts=np.column_stack((z.real,z.imag))
            keep=w>0
            hop = np.minimum((J-I)%N,(I-J)%N)
            # Bow second-neighbor edges inward so both shells remain visible in print.
            for shell, color in ((1, TEAL), (2, RED)):
                select = keep & (hop == shell)
                left, right = pts[I[select]], pts[J[select]]
                if shell == 2:
                    u = np.linspace(0, 1, 15)[None, :, None]
                    middle = .36*(left+right)
                    paths = (1-u)**2*left[:,None,:]+2*u*(1-u)*middle[:,None,:]+u**2*right[:,None,:]
                else:
                    paths = np.stack((left,right),axis=1)
                ax.add_collection(LineCollection(paths,colors=color,linewidths=1.6))
            ax.scatter(*pts.T,s=6,c=BLUE); ax.axis('equal');ax.axis('off')
            degree=int(2*np.count_nonzero(shell_weights(phase*PERIOD,cutoff)))
            ax.set_title(f'{"Minimum" if h==0 else "Maximum"} radius\n{degree} neighbors / site',fontsize=10)
    fig.savefig(ROOT/'figures/relational.png',dpi=235,bbox_inches='tight')
    plt.close(fig)
    with (ROOT/'data/relational.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['cutoff','beat_fraction','weight_shell1','weight_shell2','degree','eigenvalue_mode1']);w.writerows(rows)
    summary['nonlinear']=nonlinear_check()
    assert summary['nonlinear']['relative_energy_drift']<1e-8
    assert summary['nonlinear']['max_state_change_refined']<1e-6
    (ROOT/'data/relational.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':
    main()
