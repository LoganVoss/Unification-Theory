"""Symbolic Einstein-scalar test and independent propagation through ordered slabs."""
import csv
import json
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
NU = 49/40


def field_equations():
    u,v,x,y = coords = sp.symbols('u v X Y',real=True)
    h = sp.Function('h')(u)
    phi = sp.Function('phi')(u)
    g = sp.Matrix([[-h*(x*x+y*y),-1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,1]])
    inv = g.inv()
    gamma = [[[sp.simplify(sum(inv[a,d]*(sp.diff(g[d,c],coords[b])+sp.diff(g[d,b],coords[c])
                  -sp.diff(g[b,c],coords[d])) for d in range(4))/2) for c in range(4)]
                  for b in range(4)] for a in range(4)]
    ric = sp.Matrix(4,4,lambda b,c:sp.simplify(sum(
        sp.diff(gamma[a][b][c],coords[a])-sp.diff(gamma[a][a][b],coords[c])
        +sum(gamma[a][a][d]*gamma[d][b][c]-gamma[a][c][d]*gamma[d][a][b]
             for d in range(4)) for a in range(4))))
    scalar = sp.simplify((inv*ric).trace())
    box = sp.simplify(sum(sp.diff(inv[a,b]*sp.diff(phi,coords[b]),coords[a])
                          for a in range(4) for b in range(4)))  # sqrt(-det g) = 1
    G = sp.symbols('G',positive=True)
    grad = sp.Matrix([sp.diff(phi,c) for c in coords])
    residual = sp.simplify(ric.subs(h,4*sp.pi*G*phi.diff(u)**2) - 8*sp.pi*G*grad*grad.T)
    assert ric==sp.diag(2*h,0,0,0) and residual==sp.zeros(4) and box==0
    assert scalar==0 and g.det()==-1 and gamma[2][0][0]==x*h and gamma[3][0][0]==y*h
    return dict(determinant=-1,R_uu=str(ric[0,0]),ricci_scalar=str(scalar),
                scalar_wave_operator=str(box),nonzero_trace_reversed_Einstein_residuals=sum(e!=0 for e in residual))


def advance(nu,t):
    c = np.cos(nu*t)
    s = np.sin(nu*t)
    return np.array([[c,s/nu],[-nu*s,c]])


def evaluate(order):
    pieces=[];time=0
    exact=np.eye(2);numeric=np.eye(2)
    for nu in order:
        dt=np.pi/(4*nu)
        times=np.linspace(0,dt,301)
        for t in times:
            state=advance(nu,t)@exact
            pieces.append((time+t,nu**2,state[0,0],state[1,0],state[0,1],state[1,1]))
        D=np.array([[0,1],[-nu**2,0]])
        sol=solve_ivp(lambda t,y:(D@y.reshape(2,2)).ravel(),[0,dt],numeric.ravel(),
                      rtol=3e-13,atol=1e-14,method='DOP853')
        assert sol.success
        exact=advance(nu,dt)@exact
        numeric=sol.y[:,-1].reshape(2,2)
        time+=dt
    return np.array(pieces),dict(transfer_matrix=exact.tolist(),determinant=float(np.linalg.det(exact)),
          integrated_h=sum(n*n*np.pi/(4*n) for n in order),DOP853_max_error=float(np.max(abs(numeric-exact))))


def main():
    res={'einstein_scalar':field_equations()};rows=[]
    fig,axes=plt.subplots(1,2,figsize=(8.5,3.25),layout='constrained')
    for name,order,color in [('Weak then strong',(NU,2*NU),'#09668d'),('Strong then weak',(2*NU,NU),'#b24a31')]:
        arr,res[name]=evaluate(order)
        rows.extend([[name,*row] for row in arr])
        axes[0].plot(arr[:,0],arr[:,1]/NU**2,label=name,color=color,lw=2.3)
        axes[1].plot(arr[:,0],arr[:,2],color=color,lw=2.3)
        axes[1].scatter(arr[-1,0],arr[-1,2],color=color)
        axes[1].annotate(f'{arr[-1,2]:+.2f}',xy=(arr[-1,0],arr[-1,2]),
                         xytext=(-28,6),textcoords='offset points',color=color,fontweight='bold')
    axes[0].set(xlabel='Affine parameter u',ylabel='Relative tidal strength  h / ν²',ylim=(.6,4.4))
    axes[1].set(xlabel='Affine parameter u',ylabel='Signed separation  X / X(0)')
    axes[0].set_title('A   Equal integrated focusing',loc='left',fontsize=11)
    axes[1].set_title('B   Different exit positions',loc='left',fontsize=11)
    axes[1].axhline(0,c='0.4',lw=.8)
    for ax in axes:ax.grid(alpha=.17)
    axes[0].legend(frameon=False,fontsize=8,loc='center')
    fig.savefig(ROOT/'figures/null_lift.png',dpi=240,bbox_inches='tight')
    with (ROOT/'data/null_lift.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['order','u','h','M11','M21','M12','M22']);w.writerows(rows)
    a=np.array(res['Weak then strong']['transfer_matrix']);b=np.array(res['Strong then weak']['transfer_matrix'])
    assert np.allclose([a[0,0],b[0,0]],[.25,-.5]) and np.allclose(a[1,0],b[1,0])
    assert all(res[k]['DOP853_max_error']<1e-10 for k in ('Weak then strong','Strong then weak'))
    (ROOT/'data/null_lift.json').write_text(json.dumps(res,indent=2)+'\n')
    print(json.dumps(res,indent=2))

if __name__=='__main__':
    main()
