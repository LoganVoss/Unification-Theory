"""Retrospective free rollout from one initial phasor pair, using no later test phase."""
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp, trapezoid

ROOT=Path(__file__).resolve().parent
START,STOP=45,215

def identify(t,z,damping,rate,cubic):
    # Complex integrated first-order equations are linear in each real detuning
    # and real Duffing coefficient. Include both quadratures of each observation.
    parameters=[]
    for m in (0,1):
        design=[]; targets=[]
        for i in range(START,STOP,5):
            j=i+5
            sample=slice(i,j+1)
            ti,qi,qj=t[sample],z[sample,m],z[sample,1-m]
            target=z[j,m]-z[i,m]+trapezoid(damping[m]*qi+1j*rate*qj,ti)
            row=[trapezoid(1j*qi,ti)]
            if cubic:
                row.append(trapezoid(1j*qi*abs(qi)**2,ti))
            design.append(row);targets.append(target)
        design,targets=np.array(design),np.array(targets)
        coefficients=np.linalg.lstsq(np.vstack([design.real,design.imag]),
                                     np.r_[targets.real,targets.imag],rcond=None)[0]
        parameters.append(coefficients)
    return np.array(parameters)

def error(pred,obs):
    return float(np.linalg.norm(pred-obs)/np.linalg.norm(obs))

def main():
    frame=np.genfromtxt(ROOT/'phasors.csv',delimiter=',',names=True)
    cal=json.loads((ROOT/'results.json').read_text())
    damping=np.array(cal['deep_asymmetry_bath_amplitude_decay_hz'])*2*np.pi
    rate=np.pi*cal['thermal_calibration']['split']
    gain=cal['thermal_calibration']['gain']
    records=[]
    for drive in (5,20):
        f=frame[frame['drive_mV']==drive]
        z=np.column_stack([f['V1_inphase']+1j*f['V1_quadrature'],
                           gain*(f['V2_inphase']+1j*f['V2_quadrature'])])
        records.append((f['t_s'],z))
    report={}
    for name,cubic in [('linear',False),('onsite_duffing',True)]:
        pars=identify(*records[0],damping,rate,cubic)
        fits={}
        for drive,(t,z) in zip((5,20),records):
            t=t[START:STOP+1];obs=z[START:STOP+1]
            def rhs(_,q):
                detunings=pars[:,0].copy()
                if cubic:detunings+=pars[:,1]*abs(q)**2
                return (1j*detunings-damping)*q-1j*rate*q[::-1]
            result=solve_ivp(rhs,(t[0],t[-1]),obs[0],t_eval=t,rtol=1e-10,atol=1e-12)
            if not result.success:raise RuntimeError(result.message)
            pred=result.y.T
            independent=abs(obs[0])*np.exp(-damping*(t[:,None]-t[0]))
            fits[str(drive)]=dict(amplitude_nrmse=error(abs(pred),abs(obs)),
                                  complex_waveform_nrmse=error(pred,obs),
                                  independent_damped_amplitude_nrmse=error(independent,abs(obs)))
        report[name]=dict(low_drive_fitted_parameters=pars.tolist(),drives_mV=fits)
    (ROOT/'rollout.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
