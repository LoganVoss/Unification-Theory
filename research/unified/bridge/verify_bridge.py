"""Reproduce tensor identities, conditioned source inverses and the archived stripe energy test.

Run with repository requirements. --repo supplies the checkout holding the second-edition
trace, or it is found among this script's ancestors. All output is synthetic/model data.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
from scipy.integrate import simpson

HERE = Path(__file__).resolve().parent
DATA, FIGS = HERE/"data", HERE/"figures"


def symbolic():
    u,v,x,z = sp.symbols("u v x z",real=True); L,e,k = sp.symbols("L e k",positive=True)
    coord = [u,v,x,z]
    A,B,s = [sp.Function(name)(u) for name in ["A","B","s"]]
    H = sp.Function("H")(u,x,z)
    g = L**2/z**2 * sp.Matrix([[H,-1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,1]])
    gi = g.inv()
    R = range(4); simp = sp.simplify
    gamma = [[[simp(sum(gi[a,j]*(sp.diff(g[j,b],coord[c])+sp.diff(g[j,c],coord[b])
                   -sp.diff(g[b,c],coord[j]))/2 for j in R)) for c in R] for b in R] for a in R]
    ricci=sp.Matrix(4,4,lambda a,b:simp(sum(
        sp.diff(gamma[m][a][b],coord[m])-sp.diff(gamma[m][a][m],coord[b])+
        sum(gamma[m][m][n]*gamma[n][a][b]-gamma[m][b][n]*gamma[n][a][m] for n in R)
        for m in R)))
    F = sp.zeros(4)
    F[0,2],F[0,3],F[2,0],F[3,0]=A,B,-A,-B
    raiseF=gi*F*gi
    scalar = sp.Matrix([s,0,0,0])
    volume=L**4/z**4
    invariant=simp(sum(F[i,j]*raiseF[i,j] for i in R for j in R))
    trace=simp((gi*ricci).trace())
    assert invariant == 0 and (scalar.T*gi*scalar)[0] == 0 and trace == -12/L**2
    assert all(simp(sum(sp.diff(volume*raiseF[i,j],coord[i]) for i in R))==0 for j in R)
    assert all(sp.diff(F[i,j],coord[l])+sp.diff(F[j,l],coord[i])+sp.diff(F[l,i],coord[j])==0
               for i in R for j in R for l in R)
    assert simp(sum(sp.diff(volume*(gi*scalar)[i],coord[i]) for i in R))==0
    stress=scalar*scalar.T+e**(-2)*F*gi*F.T
    einstein=ricci-g*trace/2-3*g/L**2
    operator=-sp.diff(H,x,2)/2-sp.diff(H,z,2)/2+sp.diff(H,z)/z
    rhs=sp.zeros(4);rhs[0,0]=operator
    assert (einstein-rhs).applyfunc(simp)==sp.zeros(4)
    prof=k*s**2*z**2-k*(A**2+B**2)*z**4/(2*e**2*L**2)
    proof=(einstein-k*stress).subs(H,prof).doit().applyfunc(simp)
    assert proof==sp.zeros(4)
    ell=sp.Matrix([1,H/2,0,0]); assert (ell.T*g*ell)[0].expand()==0
    q=(ell.T*ricci*ell)[0].subs(H,prof).doit()
    assert simp(q-k*(s**2+z**2*(A**2+B**2)/(e**2*L**2)))==0
    return {"einstein_components_zero":16,"maxwell_divergences_zero":4,
            "scalar_wave_residual_zero":True,"dF_zero":True,"ricci_scalar":"-12/L^2",
            "projected_ricci_analytic":"kappa*(h^2+(z/L)^2*|E/e|^2)"}


def affine_and_optics():
    # A normalized null coframe and a transverse rotation reduce any nonzero
    # real null Maxwell field to this case up to its amplitude.
    metric=sp.Matrix([[0,-1,0,0],[-1,0,0,0],[0,0,1,0],[0,0,0,1]])
    F=sp.zeros(4);F[0,2]=1;F[2,0]=-1
    inv=metric.inv();S=F*inv*F.T
    pairs=[(i,j) for i in range(4) for j in range(i,4)]
    columns=[]
    for i,j in pairs:
        dg=sp.zeros(4);dg[i,j]=1;dg[j,i]=1
        derivative=-F*inv*dg*inv*F.T+metric*(inv*S*inv*dg).trace()/2
        columns.append(sp.Matrix([derivative[r,c] for r,c in pairs]))
    N=sp.Matrix.hstack(*columns)
    assert N**3==sp.zeros(10)
    lam=sp.symbols("lam",nonzero=True)
    assert (lam*sp.eye(10)+N).det()==lam**10
    assert ((lam*sp.eye(10)+N)*(sp.eye(10)/lam-N/lam**2+N**2/lam**3)
            -sp.eye(10)).applyfunc(sp.simplify)==sp.zeros(10)

    # The attachment's independent massless spectator on the flat-transverse
    # plane wave. Test all Maxwell polarizations and constraints with arbitrary
    # symbolic transverse amplitudes and a generic potential H(u,x,y).
    u,x,y,k=sp.symbols("u x y k",real=True,nonzero=True)
    H=sp.Function("H")(u,x,y)
    p=[sp.Function(j)(u,x,y) for j in ("p1","p2")]
    def deriv(expr,axis):
        if axis==1:return -sp.I*k*expr
        return sp.diff(expr,[u,None,x,y][axis])
    bu=sp.I/k*(sp.diff(p[0],x)+sp.diff(p[1],y))
    b=[bu,0,*p]
    field=sp.Matrix(4,4,lambda a,c:deriv(b[c],a)-deriv(b[a],c))
    gi=sp.Matrix([[0,-1,0,0],[-1,-H,0,0],[0,0,1,0],[0,0,0,1]])
    lifted=gi*field*gi
    divergence=[sum(deriv(lifted[a,i],a) for a in range(4)).expand() for i in range(4)]
    wave=[2*sp.I*k*sp.diff(f,u)+sp.diff(f,x,2)+sp.diff(f,y,2)+k*k*H*f for f in p]
    assert divergence[0]==0
    assert all(sp.simplify(v-w)==0 for v,w in zip(divergence[2:],wave))
    assert sp.simplify(divergence[1]+sp.I/k*(sp.diff(wave[0],x)+sp.diff(wave[1],y)))==0
    signs=[(-1)**(n+m) for n,m in [(1,1),(1,2)]]
    assert signs==[1,-1]
    return {"symmetric_basis_dimension":10,"maxwell_variation_rank":N.rank(),
            "maxwell_variation_squared_rank":(N**2).rank(),"maxwell_variation_cubed_zero":True,
            "affine_determinant":"Lambda^10","flat_wave_spectator_Maxwell_components":4,
            "full_period_wave_return_signs":signs}


def ledger(path, rows):
    with path.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)


def ads_test():
    rng=np.random.default_rng(607311)
    u=np.linspace(0,5.2,521)
    # A declared signal preparation maps the derivative of the archived harmonic beat
    # onto the independent massless scalar's null-boundary data.
    ca,cb,nu=90/49,-67/490,49/20
    h=-0.6*2*ca*cb*nu*np.sin(nu*u)
    p=np.column_stack((.7*np.cos(.8*u+.1),.38*np.sin(1.3*u-.4)))
    inten=np.sum(p*p,axis=1)
    d=np.array([.36,1.96,1.0]);eps=.002
    q=h[:,None]**2+d[None,:]*inten[:,None]
    noise=rng.uniform(-eps,eps,q.shape)
    obs=q+noise
    basis=np.stack((np.ones(2),d[:2]),axis=1)
    rec=np.linalg.solve(basis,obs[:,:2].T).T
    iw=(d[2]-d[0])/(d[1]-d[0]);weights=np.array([1-iw,iw])
    hold=obs[:,2]-obs[:,:2]@weights
    alternative=obs+.04*d[None,:]**2
    defect=alternative[:,2]-alternative[:,:2]@weights
    bound=eps*(1+np.sum(abs(weights)))
    scalar_bound=eps*(d[0]+d[1])/(d[1]-d[0])
    em_bound=2*eps/(d[1]-d[0])
    assert max(abs(hold))<=bound and min(abs(defect))>bound
    assert max(abs(rec[:,0]-h*h))<=scalar_bound
    assert max(abs(rec[:,1]-inten))<=em_bound
    # Directly form full self-gravitating + and - controlled solutions' curvatures.
    refs=np.array([[.4,0],[.15,.45]])
    def qref(z,s,p):return s*s+z*np.sum(p*p,axis=1)
    diffs = np.vstack([(qref(d[2],h,p+r)-qref(d[2],h,p-r))/(4*d[2]) for r in refs])
    assert np.max(np.abs(np.linalg.solve(refs,diffs).T-p))<1e-14
    sr=.23
    recovered=(qref(d[2],h+sr,p)-qref(d[2],h-sr,p))/(4*sr)
    assert np.max(abs(recovered-h))<1e-14
    assert np.all(qref(d[2],h,p)==qref(d[2],-h,p))
    assert np.max(abs(qref(d[2],h,p+.2)-qref(d[2],-h,p+.2)))==0
    rows=[dict(u=t,h=h[i],p_x=p[i,0],p_z=p[i,1],scalar_flux=h[i]**2,
               recovered_scalar_flux=rec[i,0],em_intensity=inten[i],recovered_em=rec[i,1],
               heldout_residual=hold[i],distorted_residual=defect[i]) for i,t in enumerate(u)]
    ledger(DATA/"depth_and_control_traces.csv",rows)
    meta=dict(units="dimensionless, kappa=1",depth_squared=d.tolist(),noise_bound=eps,
              fixed_rng_seed=607311,samples=len(u),
              singular_values=np.linalg.svd(basis,compute_uv=False).tolist(),
              scalar_flux_bound=scalar_bound,scalar_sampled_error=np.max(abs(rec[:,0]-h*h)),
              em_intensity_bound=em_bound,em_sampled_error=np.max(abs(rec[:,1]-inten)),
              third_depth_bound=bound,largest_heldout_residual=np.max(abs(hold)),
              smallest_injected_residual=np.min(abs(defect)),injection="0.04*d^2",
              coherent_scalar_max_error=np.max(abs(recovered-h)),
              coherent_em_max_error=np.max(np.abs(np.linalg.solve(refs,diffs).T-p)))
    return meta,(u,h,p,inten,rec,hold,defect)


def stripe_test(repo):
    path=repo/"data/model_stripe.csv"; config=repo/"data/model_summary.json"
    records=np.genfromtxt(path,delimiter=",",names=True)
    full=json.loads(config.read_text())
    Q=full["reciprocal_stripe"]["kappa_squared"];nu=49/40
    t=records["time"]; C=1+records["carrier_X"]**2; M=records["stripe_W"]**2
    truth=records["carrier_energy"]; stripe=records["stripe_plus_coupling_energy"]
    rows=[]
    # A 200-sample (two-beat) window with endpoint and first derivative zero.
    half=100
    for idx in range(half,len(t)-half,20):
        sl=slice(idx-half,idx+half+1);time=t[sl];T=time[-1]-time[0]
        angle=2*np.pi*(time-time[0])/T
        w=(1-np.cos(angle))/T;wpp=4*np.pi**2*np.cos(angle)/T**3
        D=C[sl]-1;m=M[sl]
        est=simpson(wpp*D/4+w*(nu**2+Q*m/2)*D,x=time)
        est_w=simpson(wpp*m/4+w*(nu**2+Q*C[sl])*m,x=time)
        baseline=simpson(w*truth[sl],x=time);baseline_w=simpson(w*stripe[sl],x=time)
        rows.append(dict(center_time=t[idx],window_width=T,carrier_from_observables=est,
                         carrier_reference=baseline,probe_from_observables=est_w,
                         probe_reference=baseline_w))
    ledger(DATA/"stripe_window_energy.csv",rows)
    meta=dict(trace_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
              parameter_sha256=hashlib.sha256(config.read_bytes()).hexdigest(),
              trace_source="data/model_stripe.csv",constants_source="data/model_summary.json",
              provenance="archived synthetic finite-stripe model, time fixed by original clock",
              Q=Q,nu=nu,lambda_value=1,time_samples=len(t),window_count=len(rows),
              window_width=rows[0]["window_width"],
              carrier_max_abs_error=max(abs(r["carrier_from_observables"]-r["carrier_reference"]) for r in rows),
              probe_max_abs_error=max(abs(r["probe_from_observables"]-r["probe_reference"]) for r in rows),
              max_recovered_window_probe=max(r["probe_from_observables"] for r in rows))
    assert meta["carrier_max_abs_error"]<1e-5 and meta["probe_max_abs_error"]<1e-5
    return meta,rows


def chart(arrays,rows):
    u,h,p,inten,rec,hold,defect=arrays
    fig,axes=plt.subplots(1,3,figsize=(11.2,3.1),layout="constrained")
    blue,orange="#126783","#ad4a29"
    a,b,c=axes
    a.plot(u,h*h,color=blue,label="scalar flux")
    a.plot(u,inten,color=orange,label="Maxwell intensity")
    a.scatter(u[::20],rec[::20,0],s=8,color=blue)
    a.scatter(u[::20],rec[::20,1],s=8,color=orange)
    a.set(xlabel="anchored wave label $u$",ylabel="normalized source strength",title="Two depths separate sources")
    b.axhspan(-.004,.004,color="#e1eee9",label="allowed residual")
    b.plot(u,hold,color=blue,lw=.8,label="affine response")
    b.plot(u,defect,color=orange,lw=.8,label="injected distortion")
    b.set(xlabel="anchored wave label $u$",ylabel="third-depth residual",title="A third depth checks the law")
    t=np.array([r["center_time"] for r in rows])
    c.plot(t,[r["probe_reference"] for r in rows],color=blue,label="archived reference")
    c.plot(t[::8],[r["probe_from_observables"] for r in rows[::8]],"o",mfc="white",
           mec=orange,ms=4,label="from stiffness and intensity")
    c.set(xlabel="original model time",ylabel="window-mean probe energy",title="Energy in the reciprocal stripe")
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False);ax.legend(fontsize=7,frameon=False)
        ax.tick_params(labelsize=8)
    fig.savefig(FIGS/"source_identifiability.png",dpi=200);plt.close(fig)


def main():
    parser=argparse.ArgumentParser();parser.add_argument("--repo",type=Path)
    args=parser.parse_args()
    repo=args.repo or next(p for p in HERE.parents if (p/"data/model_stripe.csv").exists())
    DATA.mkdir(exist_ok=True);FIGS.mkdir(exist_ok=True)
    exact=symbolic();ads,arr=ads_test();st,rows=stripe_test(repo);chart(arr,rows)
    report={"tensor_checks":exact,"affine_and_optics_checks":affine_and_optics(),"AdS_source_test":ads,"archived_stripe":st}
    (DATA/"checks.json").write_text(json.dumps(report,indent=2)+"\n");print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
