"""Semi-discrete tensor waves in the determinant affine model. Run with the repo dependencies."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

H = .25
FINAL_TIME = 1.1
WAVES = np.arange(3, 12)
WEIGHTS = np.exp(-.5*((WAVES-7)/1.65)**2)
WEIGHTS /= WEIGHTS.sum()
START = 1.9


def exact_mode(t, wave, initial_velocity):
    """de Sitter tensor amplitude with unit initial displacement and specified velocity."""
    def solutions(time):
        scale = np.exp(H*time)
        eta = -1 / (H*scale)
        phase = np.exp(-1j*wave*eta)
        return (1+1j*wave*eta)*phase, wave**2*eta*phase/scale
    b0, d0 = solutions(0.)
    mix = np.linalg.solve([[b0.real, b0.imag], [d0.real, d0.imag]], [1., initial_velocity])
    b, d = solutions(t)
    return (mix[0]*b.real + mix[1]*b.imag, mix[0]*d.real + mix[1]*d.imag)


def packet(z, t, h=0):
    envelope = np.zeros_like(z)
    derivative = np.zeros_like(z)
    for k, weight in zip(WAVES, WEIGHTS):
        symbol = np.sin(k*h)/h if h else k
        u, udot = exact_mode(t, symbol, -1j*k)
        plane = weight * np.exp(1j*k*(z-START))
        envelope += np.real(plane*u)
        derivative += np.real(plane*udot)
    return envelope, derivative


def packet_check(n):
    h = 2*np.pi/n
    z = h*np.arange(n)
    u0, v0 = packet(z, 0)
    def rhs(t, state):
        u, v = np.split(state, 2)
        spatial = (np.roll(u, -2)-2*u+np.roll(u, 2))/(4*h*h)
        return np.r_[v, np.exp(-2*H*t)*spatial-3*H*v]
    solution = solve_ivp(rhs,(0,FINAL_TIME),np.r_[u0,v0],t_eval=[FINAL_TIME],
                         method="DOP853",rtol=5e-12,atol=5e-13)
    assert solution.success
    field = solution.y[:n,-1]
    continuum, _ = packet(z,FINAL_TIME)
    finite_h, _ = packet(z,FINAL_TIME,h)
    relative_error = np.linalg.norm(field-continuum)/np.linalg.norm(continuum)
    solver_error = np.max(abs(field-finite_h))
    assert solver_error < 1e-10
    return {"n":n,"h":h,"relative_rms_continuum_error":relative_error,
            "max_error_against_exact_lattice_modes":solver_error}


def quadratic(gamma_a, gamma_b):
    return (np.einsum("rrl,lmn->mn",gamma_a,gamma_b)
            -np.einsum("rnl,lmr->mn",gamma_a,gamma_b))


def full_equations(wave, pol, offshell=False):
    """All metricity and trace-reversed Ricci components for an oblique Fourier mode."""
    t = .73
    a = np.exp(H*t)
    length = np.linalg.norm(wave)
    u,v = exact_mode(t,length,-1j*length)
    acceleration = -3*H*v - length**2*u/a**2 + int(offshell)
    strain = pol*u
    velocity = pol*v
    density = np.diag([-a**3,a,a,a])
    dg = np.zeros((4,4),complex)
    dp = np.zeros((4,4),complex)
    dg[1:,1:] = a*a*strain
    dp[1:,1:] = -a*strain
    gamma = np.zeros((4,4,4))
    delta = np.zeros_like(gamma,dtype=complex)
    dt_delta = np.zeros_like(delta)
    for i in range(3):
        gamma[0,i+1,i+1]=a*a*H
        gamma[i+1,0,i+1]=gamma[i+1,i+1,0]=H
        for j in range(3):
            delta[0,i+1,j+1] = a*a*(H*u+v/2)*pol[i,j]
            dt_delta[0,i+1,j+1] = a*a*(2*H**2*u+2*H*v+acceleration/2)*pol[i,j]
            delta[i+1,0,j+1] = delta[i+1,j+1,0] = pol[i,j]*v/2
            dt_delta[i+1,0,j+1] = dt_delta[i+1,j+1,0] = pol[i,j]*acceleration/2
            for l in range(3):
                spatial = .5j*(wave[j]*pol[i,l]+wave[l]*pol[i,j]-wave[i]*pol[j,l])
                delta[i+1,j+1,l+1] = spatial*u
                dt_delta[i+1,j+1,l+1] = spatial*v
    derivatives = np.stack([dt_delta, *(1j*k*delta for k in wave)])
    ric = (np.einsum("rrmn->mn",derivatives)-np.einsum("nrmr->mn",derivatives)
           +quadratic(delta,gamma)+quadratic(gamma,delta))
    equation = (ric+ric.T)/2 - 3*H**2*dg
    expected = np.zeros((4,4))
    if offshell:
        expected[1:,1:] = .5*a*a*pol
    assert np.max(abs(equation-expected)) < 1e-12
    def connection_terms(connection, p):
        return (np.einsum("mir,rn->imn",connection,p)+np.einsum("nir,mr->imn",connection,p)
                -np.einsum("rir,mn->imn",connection,p))
    derivatives_p = np.stack([np.zeros_like(dp), *(1j*k*dp for k in wave)])
    derivatives_p[0,1:,1:] = -a*(H*strain+velocity)
    compatibility = derivatives_p+connection_terms(gamma,dp)+connection_terms(delta,density)
    assert np.max(abs(compatibility)) < 1e-12
    return {"max_metricity":np.max(abs(compatibility)),
            "max_ricci_residual":np.max(abs(equation)),
            "max_difference_from_predicted_residual":np.max(abs(equation-expected))}


def main(out):
    out.mkdir(exist_ok=True,parents=True)
    rows = [packet_check(n) for n in [32,64,128,256,512]]
    for prev, row in zip(rows,rows[1:]):
        row["order"] = np.log2(prev["relative_rms_continuum_error"]/row["relative_rms_continuum_error"])
    assert abs(rows[-1]["order"]-2)<.02
    with (out/"packet.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[-1].keys())
        writer.writeheader()
        writer.writerows(rows)
    h = 2*np.pi/37
    wave = np.sin(h*np.array([1,2,3]))/h
    axis = wave/np.linalg.norm(wave)
    left = np.cross(axis,[1,0,0])
    left /= np.linalg.norm(left)
    right = np.cross(axis,left)
    plus = np.outer(left,left)-np.outer(right,right)
    cross = np.outer(left,right)+np.outer(right,left)
    checks = {}
    for name,pol in [("plus",plus),("cross",cross)]:
        assert np.max(abs(pol@axis))<1e-14 and abs(np.trace(pol))<1e-14
        checks[name] = full_equations(wave,pol)
        checks[name+"_acceleration_offset"] = full_equations(wave,pol,True)
    result = {"H":H,"Lambda":3*H**2,"packet_final_time":FINAL_TIME,"domain_length":2*np.pi,
              "packet_wavenumbers":WAVES.tolist(),"component_checks":checks,"refinement":rows}
    (out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    fig,(ax,bx)=plt.subplots(1,2,figsize=(8.4,2.75),layout="constrained")
    z=np.linspace(0,2*np.pi,601)
    for t,color,label in [(0.,"#858a90","Launch"),(FINAL_TIME,"#146480","Propagated")]:
        field,_=packet(z,t)
        ax.plot(z,field,color=color,lw=1.8,label=label)
    samples=2*np.pi*np.arange(128)/128
    finite,_=packet(samples,FINAL_TIME,2*np.pi/128)
    ax.plot(samples[::3],finite[::3],".",color="#ac512f",ms=3,label="128 sites")
    ax.set(xlabel="Comoving position",ylabel="Normalized tensor strain",xlim=(0,2*np.pi))
    ax.legend(frameon=False,fontsize=8)
    bx.loglog([r["n"] for r in rows],[r["relative_rms_continuum_error"] for r in rows],"o-",color="#ac512f")
    bx.set(xlabel="Spatial sites",ylabel="Relative RMS strain error")
    bx.set_xticks([r["n"] for r in rows],labels=[r["n"] for r in rows]); bx.minorticks_off()
    for axis_plot in (ax,bx):
        axis_plot.spines[["top","right"]].set_visible(False)
    fig.savefig(out/"tensor_packet.png",dpi=195,bbox_inches="tight")
    plt.close(fig)
    print(json.dumps({"checks":checks,"refinement":rows},indent=2))

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path(__file__).resolve().parent)
    main(parser.parse_args().out)
