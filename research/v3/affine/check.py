"""Check a metric-free affine action: nonlinear manufactured solution and action variation."""
import argparse
import csv
import json
from functools import lru_cache
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
DIM = 4
LAMBDA, KAPPA = 0.42, 1.3
S = np.sqrt(3 * LAMBDA)
ANISO = np.array([.21,-.08,-.13])
CHARGE = np.sqrt((2/3 - ANISO @ ANISO) / KAPPA)
IDENTITY = np.eye(DIM)


def fields(x):
    """Nonlinear Einstein-scalar Bianchi I solution in a time-dependent sheared chart."""
    t, _, y, _ = x
    a = np.sinh(S*t)**(1/3) * np.tanh(S*t/2)**ANISO
    jac = np.eye(DIM,dtype=np.result_type(*x))
    jac[1,0] = .27*.37*np.cos(y+.37*t)
    jac[1,2] = .27*np.cos(y+.37*t)
    g = jac.T @ np.diag([-1,*(a*a)]) @ jac
    density = np.prod(a) * np.linalg.inv(g)
    phi = CHARGE * np.log(np.tanh(S*t/2))
    return g, density, phi


def dpoint(fun, x, h):
    return np.stack([(fun(x+h*e)-fun(x-h*e))/(2*h) for e in IDENTITY])


def metric_connection(g, p, dp):
    # Differential of g = sqrt(|det P|) P^{-1}.
    pinv = np.linalg.inv(p)
    dg = np.einsum("ij,aji,kl->akl",pinv,dp,g)/2 - np.einsum("ij,ajk,kl->ail",g,dp,pinv)
    return .5*np.einsum("ul,ijl->uij",np.linalg.inv(g),
                          dg + dg.transpose(1,0,2) - dg.transpose(1,2,0))


def sym(a):
    return (a + np.swapaxes(a,-1,-2))/2


def ricci(dgamma, gamma):
    dpart = np.einsum("rrmn->mn",dgamma) - np.einsum("nrmr->mn",dgamma)
    quadratic = np.einsum("rrl,lmn->mn",gamma,gamma) - np.einsum("rnl,lmr->mn",gamma,gamma)
    return sym(dpart + quadratic)


def residual(x, h):
    @lru_cache(None)
    def state(tup):
        return fields(np.array(tup))
    def density(point):
        return state(tuple(point))[1]
    def connection(point):
        g, p, _ = state(tuple(point))
        return metric_connection(g,p,dpoint(density,point,h))
    gamma = connection(x)
    v = dpoint(lambda point:state(tuple(point))[2],x,h)
    g = state(tuple(x))[0]
    r = ricci(dpoint(connection,x,h),gamma)
    eq = r - KAPPA*np.outer(v,v) - LAMBDA*g
    return eq


def action_variation():
    """Directional derivative of the actual affine-grid action on a periodic off-shell field."""
    rng=np.random.default_rng(155492)
    shape=(3,3,3,3)
    h=.7
    def derivative(arr, axis):
        return (np.roll(arr,-1,axis)-np.roll(arr,1,axis))/(2*h)
    for _ in range(2000):
        anchor=sym(rng.normal(size=(4,4,4)))
        eigen=np.linalg.eigvalsh(ricci(np.zeros((4,)*4),anchor))
        if np.sum(eigen<0)==1 and min(abs(eigen))>.45:
            break
    else:
        raise RuntimeError("Could not find regular branch")
    gamma=anchor + .0008*sym(rng.normal(size=shape+(4,4,4)))
    phi=.02*rng.normal(size=shape)
    dg=sym(rng.normal(size=gamma.shape))
    du=rng.normal(size=phi.shape)
    def quantities(ga,u):
        v=np.stack([derivative(u,i) for i in range(4)],axis=-1)
        dga=np.stack([derivative(ga,i) for i in range(4)],axis=-4)
        k=sym(np.einsum("...rrmn->...mn",dga)-np.einsum("...nrmr->...mn",dga)
              +np.einsum("...rrl,...lmn->...mn",ga,ga)-np.einsum("...rnl,...lmr->...mn",ga,ga))
        k-=KAPPA*np.einsum("...i,...j->...ij",v,v)
        if not (np.sum(np.linalg.eigvalsh(k)<0,axis=-1)==1).all():
            raise ValueError("Signature change")
        root=np.sqrt(-np.linalg.det(k))
        return h**4*root.sum()/(KAPPA*LAMBDA), root[...,None,None]*np.linalg.inv(k)/LAMBDA,v
    _, p,v = quantities(gamma,phi)
    dp=np.stack([derivative(p,i) for i in range(4)],axis=-3)
    cov=dp+np.einsum("...mir,...rn->...imn",gamma,p)+np.einsum("...nir,...mr->...imn",gamma,p)-np.einsum("...rir,...mn->...imn",gamma,p)
    divergence=np.einsum("...iim->...m",cov)
    variation_g=-cov+sym(np.einsum("im,...n->...imn",IDENTITY,divergence))
    flux=np.einsum("...mn,...n->...m",p,v)
    variation_phi=sum(derivative(flux[...,i],i) for i in range(4))
    analytic=h**4*(np.sum(variation_g*dg)/(2*KAPPA)+np.sum(variation_phi*du))
    delta=1e-5
    fd=(quantities(gamma+delta*dg,phi+delta*du)[0]-quantities(gamma-delta*dg,phi-delta*du)[0])/(2*delta)
    np.testing.assert_allclose(fd,analytic,rtol=1e-6,atol=1e-7)
    return dict(direct_action_slope=fd,euler_lagrange_slope=analytic,absolute_difference=abs(fd-analytic))


def main(out):
    out.mkdir(parents=True,exist_ok=True)
    grid=np.array([[t,.1,y,-.2] for t in (.8,1.1,1.5) for y in (-.6,.25,.85)])
    rows=[]; previous=None
    for h in (.1,.05,.025,.0125,.00625):
        field=np.stack([residual(x,h) for x in grid])
        err=np.max(abs(field))
        ratio=None if previous is None else np.log2(np.max(abs(previous))/err)
        # Richardson cancellation of the leading h^2 coefficient on identical probes.
        rich=None if previous is None else np.max(abs((4*field-previous)/3))
        rows.append(dict(h=h,max_residual=err,order=ratio,richardson=rich))
        previous=field
    assert 1.98 < rows[-1]["order"] < 2.02
    assert 3.9 < np.log2(rows[-2]["richardson"]/rows[-1]["richardson"]) < 4.1
    # Independent analytic field-equation check in the unsheared proper-time chart.
    t=np.linspace(.7,1.7,121)
    hmean=S/(3*np.tanh(S*t))
    hdir=hmean[:,None]+S*ANISO/np.sinh(S*t[:,None])
    hdot=-S**2/(3*np.sinh(S*t[:,None])**2)-S**2*ANISO*np.cosh(S*t[:,None])/np.sinh(S*t[:,None])**2
    dotphi=CHARGE*S/np.sinh(S*t)
    e00=-np.sum(hdot+hdir**2,axis=1)+LAMBDA-KAPPA*dotphi**2
    eii=hdot+hdir*hdir.sum(axis=1)[:,None]-LAMBDA
    exact=float(max(np.max(abs(e00)),np.max(abs(eii))))
    assert exact < 1e-13
    result=dict(cosmological_constant=LAMBDA,kappa=KAPPA,anisotropy=ANISO.tolist(),charge=CHARGE,
                sample_points=grid.tolist(),homogeneous_continuum_max_residual=exact,
                action_variation=action_variation(),refinement=rows)
    (out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    with (out/"refinement.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
    hs=np.array([r["h"] for r in rows]); errs=np.array([r["max_residual"] for r in rows])
    fig,axes=plt.subplots(1,2,figsize=(8.6,3.1),layout="constrained")
    for j in range(3):
        axes[0].plot(t,hdir[:,j],label=f"axis {j+1}",lw=2)
    axes[0].set(xlabel="Proper time",ylabel="Directional expansion rate")
    axes[0].legend(frameon=False,fontsize=8)
    axes[1].loglog(hs,errs,"o-",label="Einstein–scalar residual",color="#176579")
    axes[1].loglog(hs[1:],[r["richardson"] for r in rows[1:]],"s-",label="Leading term canceled",color="#ad5229")
    axes[1].set(xlabel="Four-direction grid spacing",ylabel="Maximum component error")
    axes[1].legend(frameon=False,fontsize=8)
    for ax in axes: ax.spines[["top","right"]].set_visible(False)
    fig.savefig(out/"affine.png",dpi=190,bbox_inches="tight")
    print(json.dumps(result["action_variation"]), rows[-1])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=HERE)
    main(parser.parse_args().out)
