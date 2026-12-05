# Reproduce the research

## The Unified Field of Reality by Logan Voss

Use Python 3.12 and run from the repository root. The verifier regenerates outputs in a temporary directory, including the static apparatus calculation, simulated five-channel acquisition, fault tests and displacement-area returns. Its default checks reproduce the equations, synthetic measurements, weak-window estimator, amplitude controls, glyph and the autonomous MEMS forecast using the released phasors. Each input PDF in the historical archive is checked against its byte digest.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r research/unified/requirements.txt
python research/unified/verify.py
```

The additional published mechanical and optical analyses can retrieve their own source figures by digest. Run the following from the repository root. To run the combined verifier offline with the five original inputs, add `--gourdon /path/to/figures --mussot /path/to/optical-paper.pdf` to the three-input command below. The mechanical folder holds the two publisher JPEGs named `matter-gourdon-4.jpg` and `matter-gourdon-25.jpg`. The [comparison notes](research/unified/comparisons/README.md) identify what each published curve measures.

```sh
python research/unified/comparisons/mechanical.py
python research/unified/comparisons/optical.py
```

Run `python research/unified/apparatus/make_bench_manual.py` to typeset the printable manual and its write-in run sheet from the assembly specification, using the same pinned environment.

The [engineering release reader](research/unified/ledger/README.md) accepts synchronized pickup and port voltages with static, drag and calibration records. Its six distributed releases are simulated. The [work calculation](research/unified/area/README.md) reads independent position and speed data at successive upward crossings. It checks signs against an analytic trajectory and the earlier lattice deletion.

For a raw-data replication, fetch the following three published inputs into a local directory. The source files remain with their publishers. All three analysis scripts reject mismatched SHA-256 digests.

| Input | What it reproduces | Download and provenance |
| --- | --- | --- |
| `source.xlsx` | Raw ADC extraction, independent spectral calibration, integrated currents, 34 scored windows and full waveform comparison | [Figshare data](https://doi.org/10.6084/m9.figshare.28714484.v1) · [direct XLSX](https://ndownloader.figshare.com/files/53372669) · [complete method](research/unified/transfer/README.md) |
| `Video_Tracking_Data.zip` | Energy and work per interval, differentiation and timing controls, held-out inertia calibration | [Mendeley deposit](https://doi.org/10.17632/7yd2ntbh3w.1) · [direct tracking archive](https://data.mendeley.com/public-files/datasets/7yd2ntbh3w/files/91cc2fa5-2640-404b-8696-05f0aede2f88/file_downloaded) · [calibration](research/unified/pendulum/PROVENANCE.md) |
| `InternalResonance11_R1.pdf` | Plate frequency and phase curves, digitization windows, analytic onset and independent Floquet check | [Original author manuscript](https://hal.science/hal-02586115v1/file/InternalResonance11_R1.pdf) · [model and extraction notes](research/unified/search/README.md) |

```sh
python research/unified/verify.py --mems source.xlsx \
  --pendulum Video_Tracking_Data.zip --plate InternalResonance11_R1.pdf
```

The [second implementation](research/unified/qa/independent_transfer.py) reads the MEMS workbook and compares the published phases, work integrals and autonomous forecasts. The [independent rerun report](research/unified/qa/rerun.txt) records raw archive integrity, the number of outputs checked and numerical differences.

Build the [current manuscript](research/unified/manuscript.tex) with Tectonic. The shipped PDF uses the same artwork files as the installable LV font.

```sh
mkdir -p build
SOURCE_DATE_EPOCH=1796428800 tectonic -X compile -Z search-path=. -Z search-path=research/unified/notation research/unified/manuscript.tex --outdir build
python research/unified/notation/embed_unicode.py build/manuscript.pdf build/manuscript.pdf
```

After typesetting a release, run `python research/unified/qa/publication.py` on the published repository to check file digests, links, copyable glyphs and the original image pixels. The final build command embeds the Unicode lookup and verifies the number of copied LV symbols on every page with two PDF readers. The resulting paper is `build/manuscript.pdf`. [Published paper](The-Unified-Field-of-Reality.pdf) · [LV operator and LaTeX package](research/unified/notation/README.md) · [Original manuscripts](research/archive/README.md). To verify every object in a release checkout or complete repository ZIP, run `shasum -a 256 -c SHA256SUMS` from its root.

## Third edition

Use Python 3.12 and the pinned [requirements](requirements.txt). From the repository root:

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python research/v3/verify.py
```

The verifier rebuilds the carrier graph, square-array event, affine grid, tensor packet, self-gravitating massive carrier, two matter sectors, clocks, calibrated emulator, and both physical-data comparisons in a temporary directory. It checks the protected earlier PDFs and forecast hashes, every published numerical record, and the regenerated figure inventory. Cross-platform numerical comparisons use the earlier release's tolerance of `3e-8 + 2e-6 * abs(reference)`. The forecast used by each regenerated scoring record must match its own hash and agree numerically with the registered predictions. The original distributed forecast must pass its exact SHA-256 check.

The release check regenerated **33 numerical files, 13,907 tabular rows and eight figures**. It repeated the marker extraction from the publisher PDF and reconstructed the cold-atom results from the checksum-verified MATLAB files. The earlier release checks also regenerated 20 numerical records and nine figures for edition 1, and 21 numerical files and ten figures for edition 2.

The default run downloads four public phase-profile files from Zenodo and uses the bundled mechanical marker coordinates. Pass `--raw-dir PATH` to reuse or retain the Zenodo files. To repeat the plotted-marker extraction as well, install PyMuPDF and supply `--resonator-pdf PATH` for the [checksum-pinned publisher PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC5013651.1/PMC5013651.1.pdf). The [mechanical study notes](research/v3/hardware/README.md) give extraction details and attribution. The [prospective emulator record](research/v3/emulator/registration.json) identifies the two public commits preceding the held-out observation. Running the individual simulation scripts overwrites their outputs in the working copy. The top-level third-edition verifier uses disposable directories.

Build the PDF with Tectonic from the repository root:

```sh
mkdir -p build
SOURCE_DATE_EPOCH=1796342400 tectonic -X compile -Z search-path=. research/v3/manuscript.tex --outdir build
```

The output is `build/manuscript.pdf`. The [third-edition paper](research/archive/Unification-Theory-v3.pdf) and the [edition archive](research/archive/README.md) identify the publication copies.

## Second edition

Run from the repository root. The pinned environment uses Python 3.12.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python research/dynamics/verify.py --rerun
```

The [verifier](research/dynamics/verify.py) checks the SHA-256 manifest, tests physical identities against the published data, runs eight analysis scripts from an empty temporary data directory and compares all 21 numerical files. It also decodes ten regenerated scientific figures. The additional source-orbit illustration in the manuscript is reproduced by the archived first-edition calculation. Omit `--rerun` for the checksum and scientific acceptance checks only.

Floating-point arrays and table entries use a cross-platform comparison tolerance of `2e-8 + 2e-6 * abs(reference)`. The verifier also applies claim-specific tests, including refitting nonlinear traces, checking energy and geometric identities, and recomputing quantum response moments. Curves and figures show deterministic calculations in normalized model units.

To typeset the paper with Tectonic, run the following commands. Its first run may download standard TeX packages.

```sh
cd research/dynamics
tectonic manuscript.tex
```

This writes `manuscript.pdf`. The distributed copy is the [archived second edition](research/archive/Unification-Theory-v2.pdf). Figure data, derivations and implementations are linked from the [evidence index](EVIDENCE.md). Download and open the [interactive measurement figure](https://github.com/LoganVoss/The-Unified-Field-of-Reality/raw/refs/heads/main/research/dynamics/visualizations/bond-probe.html) in a browser to compare finite-amplitude traces and theoretical offsets offline.

## First edition

From the repository root, install the numerical environment once and run the verification command. The tested interpreter was Python 3.12.14. The pinned dependencies are in [requirements.txt](requirements.txt).

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py
```

The command starts with empty data and figure folders in a temporary directory. It copies the eight analysis programs and the [source parameters](sources/source_parameters.json), runs the calculations in dependency order, compares the results with the release and prints a pass or failure. To retain the regenerated plots, tables and individual execution logs, supply a new or empty destination.

```sh
python reproduce.py --output rebuilt
```

The [release verification record](data/reproduction_check.json) contains the software versions, completed programs, number of values compared and largest absolute difference for each numerical file. In a retained run the same report is written to `rebuilt/data/reproduction_check.json`.

## Experiments

| Program | Test or output |
| --- | --- |
| [source_return.py](code/source_return.py) | Exact frequency and amplitude checks, nonlinear anchor shooting, radius sweep, launch and solver controls |
| [source_figures.py](code/source_figures.py) | Mode superposition and calibrated nonlinear orbit, using the just-regenerated shooting results |
| [orbit_geometry.py](code/orbit_geometry.py) | Signed curvature, winding thresholds and sample refinement |
| [model_study.py](code/model_study.py) | Propagation metric, instability bands, reciprocal energy exchange and full-lattice force check |
| [model_inverse.py](code/model_inverse.py) | Weak-form reconstruction from synthetic noisy traces and a held-out wavelength |
| [model_packets.py](code/model_packets.py) | Lattice packet propagation and convergence to the continuum rays |
| [relational.py](code/relational.py) | State-dependent connectivity, graph spectrum, node relabeling and finite-amplitude backreaction |
| [null_lift.py](code/null_lift.py) | Symbolic Einstein–scalar equations and independent propagation through the two slab orders |

Each scientific program retains its own physical, numerical or symbolic checks. The release verifier also checks every row and field of the numerical records. It requires exact agreement for names, dimensions, strings and integers. For floating-point entries the admissible difference is $3\times10^{-8}+2\times10^{-6}|x_{\mathrm{release}}|$. This bound accommodates adaptive ODE steps and optimization across systems. Software version strings are recorded separately. Each regenerated scientific PNG must decode successfully and contain nonuniform image data. Fonts, compression and rasterization can vary across platforms.

The independent [visualization verification](data/interactive_verification.json) records the interactive's behavior in a browser. The [interactive figure](visualizations/phase-to-geometry.html) opens directly in a browser. The Python command covers the scientific calculations and their static figures.

## Reprocess the laboratory data

Run `python benchmark/reproduce.py --offline-plot` to regenerate the laboratory figure from the deposited matrices included here. Run `python benchmark/reproduce.py` to reconstruct those matrices from the four original, checksum-verified Zenodo files. The [benchmark methods](benchmark/README.md) document the acquisition, calibration and shot counts.

## Rebuild the manuscript

The LaTeX source reads the figures in the release. With Tectonic installed, run the following commands from the repository root. Tectonic may need a connection on the first run to obtain standard TeX resources.

```sh
cd paper
tectonic Unification-Theory.tex
```

The output is `paper/Unification-Theory.pdf`. The archived release copy is [the first-edition PDF](research/archive/Unification-Theory-v1.pdf). The [model derivation](paper/model_derivation.md) gives the coupling law, continuum limit, instability argument and precise numerical protocol for the oscillator array.
