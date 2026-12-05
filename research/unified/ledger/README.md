# Signed release-work audit

Every acquisition in this folder is synthetic. The files describe a proposed passive mechanical experiment. A carrier cart X and probe cart W drive a spring follower with displacement y=XW/L. All five signals in each run are sampled on the same 250 Hz clock. Each channel has its own calibration. There are six launches, each 8 s long. The design uses 30 nonoverlapping 250 ms work intervals from 0.25 through 7.75 s. Windows that share endpoints belong to the same release and cannot serve as independent experimental replicates.

## Run from this folder

Python 3.11+, NumPy, SciPy and Matplotlib are sufficient. The scored inputs are already included.

```sh
python analyze.py --data data --out /tmp/midpoint-release-results
python render.py
```

The numerical reader accepts the original pickup and load-cell voltages. It never imports the simulator, reads the latent trajectory or uses the launch name to choose a physical law. All monitored launches face the same gate. The rest-release name selects the diagnostic trace and sensitivity exports. Run `python generate.py` to regenerate the deterministic input fixtures, then `python analyze.py` and `python render.py` to rebuild the listed outputs in this folder. The compressed acquisition is written with a fixed gzip timestamp. The protocol JSON was frozen locally before fixture generation, SHA-256 `6772996681a8f5e041ee0a0fe40e8c34b9daa12eda998ec5518dffe8cae2b787`. This is an engineering dry run without a prospective physical registration.

## Recorded files and independent calibrations

| File | Columns and interpretation |
|---|---|
| data/observations.csv.gz | `run,t_s,X_V,W_V,y_V,port_X_V,port_W_V,port_X_valid,port_W_valid`. Voltage signs increase along the named positive coordinate. Positive port force adds work during positive motion. The missing-port case has a NaN and a zero validity flag. |
| data/calibration.csv | Seven sensors, nine independent reference levels per sensor, four repeated readings per level. `reference_SI` is metres for three pickups, newtons for the two drive-port monitors and two static force probes. `sensor_std_SI` and `reference_std_SI` are target one-reading uncertainties. Static probes span ±5 N, the drive-port monitors ±0.8 N. |
| data/static.csv | 49 independently clamped positive, negative and zero positions, with two 2-D position pickups and two signed holding forces in volts. Separate constant, linear and cross-cubic slopes are fitted per axis. The mean of the two cross-cubic slopes gives the reciprocal-law prediction. |
| data/drag.csv | Each axis has 24 zero-position, prescribed constant-velocity passes at each of seven speeds from −0.12 to +0.12 m/s, partner held at zero. A signed holding-force versus speed fit supplies each viscous coefficient and allows a zero intercept shift. A physical rig must also measure nonlinear drag and rail losses across its full excursion and speed envelope. |
| data/metrology.csv | Origin inertia for both carts, follower mass, rail inertia and geometry. Columns give nominal value, assumed conditional half-width and unit. |
| uncertainty.json | Declared release-scale gain, zero, white noise, timing, stiffness, interaction and damping envelopes. They are engineering assumptions, not inferred confidence limits on hardware. |
| data/generator_truth.json | Independent open-loop one-way integrations used to construct the replay controls. The raw-record analysis does not open this file. |

Gain fitting uses an affine reference-SI-versus-voltage regression. Separate clamped fits provide the cross-force coefficients and separate tow passes identify bath work. The conditional release-error ensemble perturbs the final gain, offset and physical-law parameters over stated envelopes. The calibration table's per-reading reference uncertainties are engineering specifications; the present model does not estimate correlated multi-sensor calibration covariance from the table. Commissioning must propagate the measured covariance and common reference biases or conservatively replace the half-widths. The nominal drag analysis assumes velocity-proportional losses.

## Incoming and generated quantities

`data/windows.csv` contains signed endpoint energy changes, the interaction potential and reflected kinetic change, both external force integrals, both viscous losses, both auxiliary inertia work integrals, both bare interaction-work predictions, both corrected energy balances, total closure error and the per-channel uncertainty/stray-work budget in joules. The second balance assigns the entire spring energy to the probe. The carrier and the probe-plus-spring predictions are equal and opposite. The two bare-body work columns generally are not.

The smoothed signals and derivatives use 21-point, fourth-degree local polynomials. The first and last 250 ms are excluded. The program uses exact 250 ms endpoints, including boundaries halfway between samples. `data/nominal_trace.csv` contains the native unsmoothed pickup observations after converting to metres and newtons, which allows other methods to use the identical acquisition. `data/skew.csv` and `data/noise.csv` separate time-shift and white-noise stress tests. `data/results.json` contains the calibrated coefficients, 30-window audit and nuisance summary for every valid run. `figures/signed_release.png` shows the results.

The illustrative loss model assigns no extra work to Coulomb friction, traction leads, eccentric riders, bearing spin, spring hysteresis, a moving base or other hidden drives. The unmetered force allowance is 0.15 mN on each axis. On a physical rig, characterize the full travel and velocity band (including speeds beyond the calibration tow), stamp optical/force channels to within 0.5 ms, measure the loaded force-chain response over the occupied bandwidth, survey gain drift and verify each actuator state. A 30 Hz minimum flat-band target is provisional and requires verification through the measured spectra and impulse response. For an attached launch or replay drive, record actual signed generalized port force and velocity; drive voltage alone requires a calibrated force-transfer model. A disconnected launch requires a verified gap and a bounded residual work path. If any unmonitored force, friction or reflected kinetic term exceeds the stated allowance, increase the uncertainty or report the test as inconclusive. Simultaneous positions alone cannot rule out a programmed force reproducing both trajectories.
