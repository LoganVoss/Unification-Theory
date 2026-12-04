"""Independent score readback and an exploratory best-constant comparison.

This supplement reads distributed observer files and uses an analytic constant
oscillator solution. The [0,8] grid stress test was added after scoring and
does not change any registered pass/fail decision.
"""
import hashlib
import json
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = ROOT/"data"
reg = json.loads((ROOT/"registration.json").read_text())
rec = json.loads((DATA/"scores.json").read_text())
for file, field in [(ROOT/"protocol.json","protocol_sha256"),(DATA/"forecast.csv","forecast_csv_sha256")]:
    assert hashlib.sha256(file.read_bytes()).hexdigest() == reg[field]
t, clean, observed, pred, flat = np.loadtxt(DATA/"holdout.csv",delimiter=",",skiprows=1).T
denom = np.sqrt(np.mean(observed**2))
def nrmse(prediction):
    return np.sqrt(np.mean((prediction-observed)**2,axis=-1))/denom
for trace, key in [(pred,"harmonic"),(flat,"constant")]:
    assert np.isclose(nrmse(trace),rec["wavelength"][key],rtol=1e-12)
for arm in ["intact","deleted"]:
    vals = np.loadtxt(DATA/("stripe_"+arm+".csv"),delimiter=",",skiprows=1).T
    ec,ew,flux = vals[5],vals[6],vals[8]
    scale = ec[0]+ew[0]
    for actual,key in [(np.max(abs((ec+ew)/scale-1)),"max_budget_residual"),
                       (np.max(abs(ew-ew[0]-flux))/scale,"max_flux_integral_residual"),
                       (np.max(ew-ew[0])/scale,"energy_gain_peak")]:
        assert np.isclose(actual,rec["exchange"][arm][key],atol=2e-13)
_,normal,faulty=np.loadtxt(DATA/"deletion_test.csv",delimiter=",",skiprows=1).T
for readings,arm in [(normal,"intact"),(faulty,"deleted")]:
    assert np.sum(readings>.03)==rec["exchange"][arm]["classifications"]

# A constant-stiffness oscillator has a known closed form and needs no ODE solver.
ic, velocity = .8,-.35
nu = rec["forecast"]["calibration"]["nu"]
kappa = rec["forecast"]["holdout_kappa"]
candidates = np.linspace(0,8,8001)
errors = []
for cs in np.array_split(candidates,32):
    frequencies = np.sqrt(nu**2+kappa**2*cs[:,None])
    modes = ic*np.cos(frequencies*t)+velocity*np.sin(frequencies*t)/frequencies
    errors.extend(nrmse(modes))
chosen = np.argmin(errors)
# Reverse triangle inequality; derivative bounded pointwise over all C>=0.
lip = kappa**2/(2*nu)*(abs(ic)*t.max()+abs(velocity)*(t.max()/nu+1/nu**2))/denom
gap = float(candidates[1]-candidates[0])
theta = rec["forecast"]["theta"]
amplitude = np.hypot(*theta[1:])
summary = dict(scope="Exploratory post-score sensitivity; frozen gates unaffected.",
               constant_search_interval=[0,8],constant_grid_spacing=gap,
               best_grid_stiffness=float(candidates[chosen]),best_grid_NRMSE=errors[chosen],
               NRMSE_Lipschitz_bound=lip,
               entire_interval_NRMSE_lower_bound=errors[chosen]-.5*gap*lip,
               two_sided_95pct_binomial_upper_0_of_200=1-.025**(1/200),
               two_sided_95pct_binomial_lower_200_of_200=.025**(1/200),
               fitted_normalized_long_wave_speed_range=[np.sqrt(theta[0]-amplitude),
                                                        np.sqrt(theta[0]+amplitude)])
(DATA/"sensitivity.json").write_text(json.dumps(summary,indent=2)+"\n")
print(json.dumps(summary,indent=2))
