# Physical quartic-coupling test and targeted data screen

[The circular-plate experiment](https://doi.org/10.1007/s11012-020-01132-2) has the matching 1:1 cross-cubic force and two physical accelerometers. We tested its mode-bifurcation frequency and phase against a conservative ideal-plate prediction. The squared-amplitude onset extrapolation misses the ideal prediction by 0.373 Hz on a 4.60 Hz mode splitting. The measured relative phase above onset is within 0.0065π of the predicted quadrature throughout 112–115 Hz. Positive physical evidence for pump-induced transverse stiffness coexists with a quantitative departure from the ideal model. Continuous sustaining drive prevents an autonomous energy-balance test.

## Reproduce

Run with NumPy, SciPy, Matplotlib and pdfplumber. The local source PDF is checksum-verified. If the specified path does not exist, the script downloads the HAL revision there.

    python plate.py /tmp/givois-author-manuscript.pdf

The results file plate_results.json records analytic and numerical predictions, the fitted intercepts and readout phases. The table plate_bins.csv contains 0.1 Hz median summaries of the published measured curves. The vector figure plate_onset.pdf visualizes the transformed readouts. The derivation and interpretation appear in chapter.tex. The code uses plotted path colors and axis tick coordinates from the [paginated author manuscript](https://hal.science/hal-02586115v1/file/InternalResonance11_R1.pdf), manuscript page 14, Fig. 10a,b (zero-based PDF index 14). Amplitude and phase are summarized separately by frequency bin. Polygon vertices are graphical sampling points. Window sensitivity supplies no statistical confidence interval. Both frequencies are sourced from the same plate in the vanishing-amplitude limit. The independently calculated ideal cross/self coupling ratio is in Table 2.

## Scope of the screen

The five rows of screening.csv compare mechanisms, instruments, actuation and archive access. The query targeted a bidirectional mechanical quartic link near 1:1, or 2:2 in the energy-exchange term, with a finite released pump, simultaneous signed independent observables, and actuator calibration. Searches included mixed cubic forces, named 1:1 circular-plate studies, mechanical Duffing release and near-degenerate ringdown, and the authors' primary repositories. The two near-matches with public transient files are the [4TU data](https://doi.org/10.4121/21428517) and [Zhang et al. Figshare release](https://doi.org/10.6084/m9.figshare.28714484.v1). The former records a mixed optical signal. The latter uses a different physical coupling and is analyzed in the companion transfer directory. No qualifying open released-pump trace was identified among the screened sources. The plate comparison uses an independently predicted observable accessible in physical data.

The archive_inventory.json manifest lists the 205 members of the 32,029,793-byte de Jong ZIP inspected directly, including the original repository download URL, MD5 and SHA-256. Separate directories for successive ringdowns are separate trials. The authors' detection model explicitly distinguishes the measured superposition from the two simulated modal contributions.
