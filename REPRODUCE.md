# Reproduce the results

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

The output is `paper/Unification-Theory.pdf`. The release copy is [Unification-Theory.pdf](Unification-Theory.pdf) at the repository root. The [model derivation](paper/model_derivation.md) gives the coupling law, continuum limit, instability argument and precise numerical protocol for the oscillator array.
