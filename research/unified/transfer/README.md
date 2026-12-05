# Simultaneous energy transfer in two physical MEMS resonators

Hemin Zhang, Haojie Li, Jiangkun Sun et al., [*Coherent energy transfer in coupled nonlinear microelectromechanical resonators*](https://doi.org/10.1038/s41467-025-59292-2), Nature Communications 16 (2025), [deposited numerical data version 1](https://doi.org/10.6084/m9.figshare.28714484.v1). This record is separate from the 2016 Sun et al. plate/beam measurements.

The [DataCite metadata for the dataset](https://api.datacite.org/dois/10.6084/m9.figshare.28714484.v1) specifies [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The paper itself is CC BY-NC-ND. This bundle reproduces no source article illustrations. The plot, numerical derivatives and code here are independent analyses of the separately deposited numbers. Download the original data on demand. Figshare's published MD5 and the analysis SHA-256 pin the workbook.

## Reproduction

Requires Python 3.11 or later, NumPy 2, SciPy and Matplotlib. Run in this directory:

```sh
mkdir -p cache
curl -fL https://ndownloader.figshare.com/files/53372669 -o cache/source.xlsx
python extract.py cache/source.xlsx cache/traces.npz
python analyze.py cache/traces.npz
python rollout.py
```

The identical workbook is [also distributed by PMC](https://pmc-oa-opendata.s3.amazonaws.com/PMC12022049.1/41467_2025_59292_MOESM3_ESM.xlsx). File size 108,928,277 bytes; MD5 `002e91e0b60c230a49ac98a2dd98b4f6`; SHA-256 `a0bee883c8883904b8a7f88375d27239aec4fcecf424dc4dafce8d9ffea118fa`.

* `phasors.csv` contains the reanalyzed 1 ms quadrature estimates in volts before relative channel gain correction. The two initial drives are different acquisitions. Within each drive the two ADC streams are simultaneous to 0.30 ns on their deposited clocks. Source worksheet “Fig.3a and 3d”, columns B,C / E,F (5 mV) and I,J / L,M (20 mV), rows 4 onward. The first contiguous 0.4 s is used in each run. A longer portion of the 20 mV spreadsheet has a time gap, outside the evaluation window. No attempt is made to stitch it. The sheet contains signed RF voltages including drive-on and drive-off portions.
* `windows.csv` contains signed measured balances and predicted integrals over all 34 evaluated windows, normalized separately to each initial pre-switch total. The quartic coefficient is trained in common voltage units *before* this normalization.
* `results.json` records calibrated parameters, errors, sensitivity checks and conditional bounds. `sensitivity.csv` gives all parameter scenarios with both drive levels. The 500-, 1000- and 2000-sample demodulation checks use essentially the same endpoints to within one averaging block. The default averaging window contains approximately 123 mechanical cycles.
* Joint calibration uses separate source sheets “Fig.1c” (power spectra from squared ASD, two Lorentzians, 40-neighbor frequency averages with 20 and 80 as checks) and “Fig.4a” / “Fig.4b” (first scanning column B, deepest detuning), independent of the paired test transients. The near-symmetric endpoint readout in column AB is an alternative sensitivity assumption only. The linewidth fit assumes independent modal noise; the paper describes competing voltage-source noise, two transimpedance chains, bandwidth and geometric sensitivity. We cannot independently recover absolute energy in joules, or identify slow readout drift. No phase offset is fit to the ringdown observations. The demodulation uses the actual time column for each channel.
* Transfer residuals use integrated flows (trapezoid), avoiding numerical derivatives of noisy observations. With mass-normalized coordinates and a common normalized voltage energy scale, linear-coupling current is proportional to Im(z₂ z₁*). The predicted negative current into channel 2 and the positive current into channel 1 are assessed against their independent damping-corrected amplitude-squared changes. The difference rejects common-mode energy losses more efficiently than the joint score; their sum reports the separate closure limitation.
* The quartic comparison is a rotating-wave prediction on the measured device coordinates. It is proportional to −Im[(z₂z₁*)²]. The mixed-coefficient compatibility interval solves the exact one-dimensional least-squares inequality for the 10% threshold, conditional on the chosen calibration and these two traces. The site-bond sign follows from the real midpoint expansion. The quartic-only fit and the mixed fit estimate a common coefficient on the 5 mV run and use it unchanged on the 20 mV run. This is retrospective cross-drive testing, not preregistration and not a forecast of phase without test measurements.
* No row of the authors’ published calculated energy-transfer panels (Fig.4i–l), or any simulation curve, enters the result. The oscillator model in the paper has a mechanical linear link and site Duffing terms. In equal-mass normal coordinates, site Duffing terms themselves generate mixed quartics, so the result is coordinate-specific. The device does not test macroscopic metric universality.

Input/output conventions and formulas are in `chapter.tex`. All relative RMSE values divide the Euclidean prediction residual norm by the measured target norm. The joint target stacks both channel balances. The lower-dimensional differential target retains (B₁−B₂)/2. The decision range across selected parameter scenarios is not a confidence interval.

The separate autonomous forecast in `rollout.py` uses only the published reduced phasors and independent-calibration results. It estimates site detunings and optional onsite Duffing coefficients on 34 nonoverlapping 5 ms windows of the lower-drive record and initializes the second drive from one observed phase pair at 45.5 ms. Subsequent samples are used only for scoring. The voltage envelope and frequency errors are preserved in `rollout.json`.
