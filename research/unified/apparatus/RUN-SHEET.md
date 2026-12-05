# Passive release | bench record

**One sheet per attempted release.** Operator ______  UTC start ______  Blind run ID ______  Repeat ___ of ___

| Before release | Enter a value or a signed, dated record ID |
|---|---|
| Hardware and analysis lock | Drawing/build revision ______  Configuration ID ______  Acquisition/analysis commit ______  Frozen protocol and uncertainty-file hashes ______ |
| Allocation | Blinded phase/configuration code ______  Key custodian ______  Calibration or held-out release ______  Repeat allocation and unblinding date ______ |
| Geometry and signs | X/W/y origin references ______  Positive-axis and positive-force push checks ______  Independent static force-map and metrology IDs ______ |
| Dynamic calibration | Installed travel X/W/y (mm) ______  Signed speed range X/W (m/s) ______  Signed force range X/W (N) ______  Loaded bandwidth (Hz) ______ |
| Loss and stray work | Tow/reversal and crossed-motion calibration ID ______  Friction, leads, base and tilt bounds (J/window) ______  Residual unmetered force X/W (N) ______ |
| Clock and trigger | Shared clock/rate ______  Sync-event ID and measured residual skew (ms) ______  X/W pad disengagement times ______  Final disengagement defines t=0 ______ |
| Two external ports | X cell / gap channel / zero / status ______  W cell / gap channel / zero / status ______  Current or bypass-force bound ID ______ |
| Blind decisions | Per-channel slope limits ______  RMS ceiling ______  Minimum signal/uncertainty ______  Signed-work, exclusion and repeat rules ID ______ |

**After acquisition.** Actual X,W and velocities at release ______  Peak travel/speed/port force ______  Stop, gap, clipping, dropout or drift flags with times ______. Preserve the untrimmed capture including pretrigger and failed attempts. Raw file IDs + SHA-256 manifest ______  Gap/trigger sidecar IDs ______  Analysis-input hash ______  Results hash ______.

**Ledger handoff.** Keep both signed force channels in volts and record a missing port as invalid. The export header is

    run,t_s,X_V,W_V,y_V,port_X_V,port_W_V,port_X_valid,port_W_valid

Use the blind ID in every row. The supplied reader expects an 8 s export starting at zero on a uniform 250 Hz grid (2,001 samples) and separate calibration.csv, static.csv, drag.csv and metrology.csv files. Its design limits are ±40/50/20 mm for X/W/y and ±0.8 N per port. Its 30-window gates require each slope in [0.80, 1.20], relative RMS <0.20, signal/uncertainty >5 and matching work of both signs on each channel. These verdicts use design assumptions until measured nuisance parameters, calibration ranges and loss models have replaced and validated them. Protocol and uncertainty JSON files load beside the script. [Analyzer](../ledger/analyze.py) · [Input schemas and assumptions](../ledger/README.md)

**Disposition.** Valid pass / valid fail / inconclusive / invalid ______  First failed gate, reason and timestamp ______  Independent reviewer ______  Replacement run ID (if any) ______. Retain the original ID and files. Unblind after recording the disposition.
