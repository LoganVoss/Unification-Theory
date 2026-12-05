# The Unified Field of Reality

**Logan Voss** · Mathematical and experimental physics · 4 December 2026

[**Read The Unified Field of Reality by Logan Voss (PDF)**](The-Unified-Field-of-Reality.pdf) · [Evidence by claim](EVIDENCE.md) · [Reproduce the research](REPRODUCE.md) · [Historical manuscripts](research/archive/README.md)

Can a spring network that changes a wave’s speed also generate Einstein gravity? The original scalar carrier gives a Lorentzian wave metric and a measurable recoil. Its beat also produces negative null curvature where canonical Einstein matter requires a nonnegative value. Adding four signed currents and an independent transport connection gives a precise alternative. Their stationary force balance produces the affine determinant. Its mathematical relationship to first-order gravity and its finite-rate limitations are derived in the paper.

## Where does the spring energy go?

For the proposed interaction $U_\times=gX^2W^2/2$, watch a carrier and a probe on the same release. Plot $X^2$ horizontally and $W^2$ vertically. Between probe zeros, close the curve along the horizontal axis. The signed area $A$ predicts work into the probe, $-gA/2$. Clockwise loops deliver probe energy. The proof also predicts exactly how much energy the carrier must supply. [Proof and sampling error](research/unified/area/chapter.tex) · [Every numerical return](research/unified/area/returns.csv)

A published mechanical experiment recorded both accelerations on the same release. Its spring depends on the distance between its endpoints. Static extrapolation separates a cubic from a linear law, while the dynamic trace leaves large errors for both models. Translating both endpoints together separates that attachment from the original midpoint spring. [Download 326 paired accelerations (CSV)](research/unified/comparisons/mechanical_attached_accelerations.csv) · [Primary mechanical measurements](https://doi.org/10.1016/j.jsv.2006.06.074) · [Force points, release comparison and source screening](research/unified/comparisons/README.md)

The tabletop design uses a passive slide multiplier. A roller at distance $L$ sets the rail angle and a follower travels by $y=XW/L$. Loading the follower with a spring realizes the required energy in ideal geometry. Two signed force monitors identify work supplied by an actuator. The package specifies dimensions, travel, sensors, a signed force map, loss and inertia calibration, launch procedure and acceptance criteria. A physical measurement of this device remains open. [Printable bench manual](research/unified/apparatus/bench-manual.pdf) · [Bench run sheet](research/unified/apparatus/RUN-SHEET.md) · [Build and calibration guide](research/unified/apparatus/ASSEMBLY.md) · [Release protocol and voltage files](research/unified/ledger/README.md)

![Geometry of the passive spring multiplier and its two carriages](research/unified/apparatus/passive_multiplier.png)

## What the measurements say

| System | Prediction and observation |
| --- | --- |
| Released primary and absorber | The calibrated cubic-plus-linear force predicts three withheld loads with 2.61% error. The best linear fit gives 60.26%. Predicting the second accelerometer from the first gives 88.2% error with the cubic and 86.5% with it removed. [Same-release measurements](research/unified/comparisons/free_absorber.pdf) |
| Proposed midpoint device | In six simulated launches, three reciprocal preparations pass both work tests. A driven replay matches both positions within 7.23 nm yet fails the measured carrier-work test. Removing a force monitor makes the verdict inconclusive. [Signals, calibration and scores](research/unified/ledger/data/results.json) |
| Two silicon resonators | 800,000 simultaneous voltage pairs resolve seven reversals of energy transfer. A calibrated linear current evaluated at the measured phase has 6.16% and 4.47% differential error. The two-channel balances still show deficits of 5.56% and 8.02%. A quartic-only fit transferred from the lower drive misses the higher-drive current by 644%. [Data and independent checks](research/unified/transfer/README.md) |
| Circular plate | A mixed-quartic model predicts a transverse instability at 111.456 Hz from two small-amplitude frequencies. A published experimental branch extrapolates to 111.083 Hz and its relative phase approaches quadrature. The plate is driven during acquisition. [Derivation and measured curves](research/unified/search/README.md) |
| Double pendulum | Simultaneous video tracks and component metrology give a test of hinge work in joules across three releases. Bare-component predictions give 13.2–13.9% normalized error. Advancing one channel by 0.25 s gives 363–462%. [Measurements and provenance](research/unified/pendulum/PROVENANCE.md) |
| Numerical ring | A publicly frozen second-wavelength forecast gives 1.524% error. Removing the carrier recoil gives a 38.009% excess in the energy budget. [Protocol, forecasts and complete numerical records](research/v3/emulator/README.md) |

![Signed transfer measured in two silicon-resonator ringdowns and competing predictions](research/unified/transfer/transfer.png)

## Field equations and observations

The paper derives a tensor response from the polynomial cell, then gives explicit bounds for lattice-spacing corrections, cell response time, differences between matter cones and a massive phase clock. In an exact mixed-source anti-de Sitter wave, curvature at two depths separates scalar flux from Maxwell intensity. A third depth tests that separation. The same observation criterion yields a stable, intensity-only estimate of stored energy on the archived oscillator stripe. [Editable paper](research/unified/manuscript.tex) · [Cell calculations](research/unified/affine/results.json) · [Exact tensor and inverse checks](research/unified/bridge/data/checks.json)

## Writing the LV operator

The exact one-character symbol is **** (private-use U+E000, in **LV Manuscript**). The portable spelling is **ℒ𝒱**. Read ℒ𝒱ₐⁿ(x) as “advance the state x by n steps at fixed reference a.” In the spring experiment one step can be the return to an upward probe crossing. The symbol keeps that choice explicit across a sum of measured energy transfers. The PDF embeds the font. [Copy one character](research/unified/notation/LV.txt) · [Font, LaTeX and worked notation](research/unified/notation/README.md)

![Chalkboard source, measured outline overlaid on source, and the typeset operator](research/unified/notation/comparison.png)

Earlier research and the preceding release are preserved byte for byte in the [edition archive](research/archive/README.md).
