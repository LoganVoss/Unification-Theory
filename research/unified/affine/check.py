"""Polynomial affine cell: force balance, Ward tests, TT rejection and driven response."""
from pathlib import Path
import argparse
import csv
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np
from scipy.optimize import root
from scipy.integrate import solve_ivp

ETA=np.diag([-1.,1.,1.,1.])
I,J=np.triu_indices(4)
SLOTS=np.where(I==J)[0]
IDENTITY=np.eye(4)
START=IDENTITY[I,J]
READER=1


def frame(y):
    j=np.zeros((4,4),dtype=y.dtype)
    j[I,J]=y
    return j


def cell(y,k,xi=0.):
    """Direct polynomial value, force and Hessian in an upper-triangular local gauge."""
    j=frame(y)
    p=j@ETA@j.T
    diag=np.diag(j)
    value=.5*np.sum(k*p)-np.prod(diag)
    grad=(k@j@ETA)[I,J]
    hess=k[I[:,None],I[None,:]]*(J[:,None]==J[None,:])*np.diag(ETA)[J[:,None]]
    for a,slot in enumerate(SLOTS):
        grad[slot]-=np.prod(np.delete(diag,a))
        for b,other in enumerate(SLOTS):
            if a!=b: hess[slot,other]-=np.prod(np.delete(diag,[a,b]))
    if xi:
        projection=p[READER,READER]
        first=2*(I==READER)*np.diag(ETA)[J]*j[READER,J]
        second=np.diag(2*(I==READER)*np.diag(ETA)[J])
        value+=xi*projection**2/2
        grad+=xi*projection*first
        hess+=xi*(np.outer(first,first)+projection*second)
    return value,grad,hess


def residual(k,p):
    """Dimensionless Ward violation with the overall normalization marginalized."""
    product=p@k
    return np.linalg.norm(product-IDENTITY*np.trace(product)/4)/np.linalg.norm(product)


def solve_cell(k,xi):
    eq=lambda y:cell(y,k,xi)[1]
    jac=lambda y:cell(y,k,xi)[2]
    sol=root(eq,START,jac=jac,tol=1e-12)
    assert np.max(abs(eq(sol.x)))<2e-12
    j=frame(sol.x)
    assert np.all(np.diag(j)>0)
    p=j@ETA@j.T
    value,_,_=cell(sol.x,k,xi)
    # Also test every full-frame Euler derivative, including the six omitted coordinates.
    cof=np.empty_like(j)
    for a in range(4):
        for b in range(4):
            cof[a,b]=(-1)**(a+b)*np.linalg.det(np.delete(np.delete(j,a,axis=0),b,axis=1))
    full=k@j@ETA-cof
    full[READER]+=2*xi*p[READER,READER]*(j@ETA)[READER]
    assert np.max(abs(full))<4e-12
    return p,value,np.max(abs(full))


def static_cells(out):
    rng=np.random.default_rng(40491)
    rows=[]
    for trial in range(48):
        s=np.triu(rng.normal(0,.15,(4,4)),1)+np.diag(np.exp(rng.normal(0,.12,4)))
        k=s.T@ETA@s
        expected=np.sqrt(-np.linalg.det(k))
        for xi in (0.,.04):
            p,value,force=solve_cell(k,xi)
            rows.append(dict(trial=trial,xi=xi,condition=np.linalg.cond(k),full_force=force,
                             relative_action_error=abs(value/expected-1),
                             relative_density_error=np.linalg.norm(p-expected*np.linalg.inv(k))/np.linalg.norm(p),
                             ward_defect=residual(k,p)))
    with (out/"static_cells.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    ideal=[r for r in rows if r["xi"]==0]; scaffold=[r for r in rows if r["xi"]!=0]
    assert max(r["relative_density_error"] for r in ideal)<1e-11
    assert min(r["ward_defect"] for r in scaffold)>1e-3
    return rows,{"cells":len(ideal),"raw_max_scaled_action_error":max(r["relative_action_error"] for r in ideal),
                 "raw_max_relative_density_error":max(r["relative_density_error"] for r in ideal),
                 "raw_max_ward":max(r["ward_defect"] for r in ideal),
                 "scaffold_ward_range":[min(r["ward_defect"] for r in scaffold),max(r["ward_defect"] for r in scaffold)]}


def no_tensor_projection():
    rng=np.random.default_rng(827)
    worst=0.
    for _ in range(100):
        k=rng.normal(size=3)
        n=k/np.linalg.norm(k)
        transverse=np.eye(3)-np.outer(n,n)
        f,g=rng.normal(size=2)
        h=f*np.eye(3)+g*np.outer(k,k)
        tt=transverse@h@transverse-transverse*np.trace(transverse@h)/2
        worst=max(worst,np.linalg.norm(tt)/np.linalg.norm(h))
    assert worst<1e-14
    return worst


def dynamics(out):
    # Select a single spatial shear channel. This is the full ten-coordinate
    # linearized force from the cell, driven by a time-dependent K_12=K_21.
    beta=2.
    raw_hessian=cell(START,ETA)[2]
    stabilized=raw_hessian-beta*raw_hessian@raw_hessian
    omega2=-stabilized
    assert np.min(np.linalg.eigvalsh(omega2))>0
    shear=np.zeros((4,4));shear[1,2]=shear[2,1]=1
    mixed=(shear@ETA)[I,J]
    target=-np.linalg.solve(raw_hessian,mixed)
    rows=[]
    for frequency in (.05,.1,.2,.4,.65,.85):
        target_driven=np.linalg.solve(omega2-frequency**2*np.eye(len(I)),omega2@target)
        # Prepared drive solution, with no free high-frequency ringing.
        def rhs(t,state):
            x,v=np.split(state,2)
            return np.r_[v,-omega2@(x-target*np.cos(frequency*t))]
        times=np.linspace(0,2*np.pi/frequency,301)
        sol=solve_ivp(rhs,(0,times[-1]),np.r_[target_driven,np.zeros_like(target)],t_eval=times,
                      method="DOP853",rtol=7e-11,atol=8e-13)
        assert sol.success
        response=sol.y[:len(I)]
        error=np.max(np.linalg.norm(response-target[:,None]*np.cos(frequency*times),axis=0))/np.linalg.norm(target)
        predicted=frequency**2/(1-frequency**2)
        assert abs(error-predicted)<3e-8
        rows.append(dict(frequency_ratio=frequency,tracking_error=error,bound=predicted))
    with (out/"frequency.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    return rows,{"raw_hessian_eigenvalues":np.linalg.eigvalsh(raw_hessian).tolist(),
                 "stabilized_hessian_eigenvalues":np.linalg.eigvalsh(stabilized).tolist(),
                 "max_error_vs_predicted_gain":max(abs(r["tracking_error"]-r["bound"]) for r in rows)}



def maxwell_cells(out):
    # Independently solve the joint polynomial cell and the unconstrained density law.
    aind,bind=np.triu_indices(4,1)
    s=np.array([[1.1,.09,-.04,.02],[0,.95,.12,-.03],[0,0,1.06,.07],[0,0,0,1.02]])
    k=s.T@ETA@s
    field=np.array([[0.,.7,-.35,.21],[-.7,0.,.12,.51],[.35,-.12,0.,-.27],[-.21,-.51,.27,0.]])
    p0,_,_=solve_cell(k,0)
    def sympack(values):
        matrix=np.zeros((4,4),dtype=values.dtype)
        matrix[I,J]=matrix[J,I]=values
        return matrix
    rows=[]
    for strength in (.025,.05,.1,.2):
        f=strength*field
        def polynomial(v):
            y=v[:len(I)]; j=frame(y); q=np.linalg.det(j)
            b=np.zeros((4,4));b[aind,bind]=v[len(I):];b-=b.T.copy()
            raised=ETA@b@ETA
            fv=j.T@f@j
            gy=cell(y,k)[1]+(f@j@raised)[I,J]
            gy[SLOTS]+=np.sum(b*raised)*q/(4*np.diag(j))
            return np.r_[gy,(q*b-fv)[aind,bind]]
        z0=np.r_[START,np.zeros(6)]
        sol=root(polynomial,z0,tol=1e-12)
        assert np.max(abs(polynomial(sol.x)))<2e-12
        j=frame(sol.x[:len(I)]);pp=j@ETA@j.T
        def density_action(v):
            p=sympack(v);q=np.sqrt(-np.linalg.det(p))
            em=np.einsum("mr,ns,mn,rs",p,p,f,f)
            return .5*np.sum(k*p)-q-em/(4*q)
        def gradient(v):
            return np.array([density_action(v+1j*1e-20*e).imag/1e-20 for e in np.eye(len(v))])
        other=root(gradient,p0[I,J],tol=1e-12)
        assert np.max(abs(gradient(other.x)))<2e-12
        difference=np.max(abs(pp-sympack(other.x)))
        assert difference<2e-11
        rows.append(dict(field_strength=strength,full_joint_force=np.max(abs(polynomial(sol.x))),
                         independently_solved_density_difference=difference,
                         response_from_vacuum=np.linalg.norm(pp-p0)/np.linalg.norm(p0)))
    with (out/"maxwell_cells.csv").open("w",newline="") as of:
        w=csv.DictWriter(of,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    return {"max_density_discrepancy":max(r["independently_solved_density_difference"] for r in rows),
            "small_field_response_order":np.log2(rows[1]["response_from_vacuum"]/rows[0]["response_from_vacuum"])}


def main(out):
    out.mkdir(parents=True,exist_ok=True)
    st,ss=static_cells(out);dr,ds=dynamics(out)
    summary={"static":ss,"dynamic":ds,"Maxwell":maxwell_cells(out),"max_scalar_tt_projection":no_tensor_projection()}
    (out/"results.json").write_text(json.dumps(summary,indent=2)+"\n")
    fig,(ax,bx)=plt.subplots(1,2,figsize=(8.4,2.55),layout="constrained")
    for key,col,marker,name in [(0.,"#166783","o","Oriented volume"),(.04,"#ae522f","s","Fixed directional term")]:
        rows=[r for r in st if r["xi"]==key]
        ax.semilogy([r["condition"] for r in rows],np.maximum(2e-17,[r["ward_defect"] for r in rows]),
                    marker,ms=3,alpha=.8,color=col,label=name)
    ax.set(xlabel="Condition number of applied matrix",ylabel="Normalized tensor residual")
    ax.legend(frameon=False,fontsize=8,loc="center")
    w=np.linspace(.045,.86,140)
    bx.loglog(w,w*w/(1-w*w),color="#166783",label="Tracking bound")
    bx.plot([r["frequency_ratio"] for r in dr],[r["tracking_error"] for r in dr],
            "o",color="#ad552a",ms=4,label="Driven shear")
    bx.set(xlabel="Drive / lowest current frequency",ylabel="Relative tracking error")
    bx.set_xticks([.05,.10,.20,.40,.80],labels=["0.05","0.10","0.20","0.40","0.80"])
    bx.xaxis.set_minor_formatter(NullFormatter())
    bx.legend(frameon=False,fontsize=8)
    for axis in (ax,bx):axis.spines[["top","right"]].set_visible(False)
    fig.savefig(out/"affine_cells.png",dpi=200,bbox_inches="tight")
    plt.close(fig)
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path(__file__).resolve().parent)
    main(parser.parse_args().out)
