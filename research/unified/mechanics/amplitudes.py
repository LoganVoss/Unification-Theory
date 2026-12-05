"""Separate quartic and sextic conservative forces with an amplitude holdout."""
import csv
import json
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent

def run():
    rng=np.random.default_rng(773291)
    x=1.1
    widths=np.array([.4,.75,1.05])
    beta, d, s=.18,.7,.19
    coeff=[]
    raw=[]
    for w in widths:
        px=[];pw=[]
        for repeat in range(16):
            for a,b in [(1,1),(1,-1),(-1,1),(-1,-1)]:
                X,W=a*x,b*w
                fx=-beta*W-d*X*W**2-s*X*W**4
                fw=-beta*X-d*X**2*W-2*s*X**2*W**3
                fx,fw=np.array([fx,fw])+rng.normal(scale=.003,size=2)
                raw.append([repeat,X,W,fx,fw])
                px.append(-a*fx/(x*w*w));pw.append(-b*fw/(x*x*w))
        coeff.append([np.mean(px),np.mean(pw)])
    obs=np.asarray(coeff)
    fits=[];pred=[]
    for j in (0,1):
        model_matrix=np.column_stack([np.ones(2),(1+j)*widths[:2]**2])
        fit=np.linalg.solve(model_matrix,obs[:2,j]);fits.append(fit.tolist())
        pred.append(float(fit@[1,(1+j)*widths[2]**2]))
    miss=np.abs(np.array(pred)-obs[-1])
    assert np.max(miss)<.015
    assert max(abs(np.array(fits)[:,1]-s))<.015
    assert np.min(np.abs(obs[1]-obs[-1]))>.08
    with (ROOT/'amplitude_forces.csv').open('w',newline='') as handle:
        writer=csv.writer(handle);writer.writerow(['repeat','X','W','F_X','F_W']);writer.writerows(raw)
    result=dict(kind='synthetic force observations',true_coefficients=[beta,d,s],widths=widths.tolist(),
                inferred_quartics_per_width=obs.tolist(),separate_quartic_and_sextic_fits=fits,
                high_width_predicted=pred,high_width_abs_error=miss.tolist(),
                previous_width_constant_abs_error=np.abs(obs[1]-obs[-1]).tolist())
    (ROOT/'amplitudes.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))
if __name__=='__main__':
    run()
