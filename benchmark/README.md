# Laboratory comparator

![Measured two-point velocity correlations from Tajik et al.](correlations.png)

After a quench in a pair of one-dimensional Bose gases, a band of negative velocity correlation moves away from the diagonal. The six panels show measurements at 0, 5 and 10 ms for two preparations. Axes show the actual sampled positions in each scan. All six panels use the same clipped color range. Central equal-position values can exceed that range. This separate apparatus supplies an empirical comparison for propagation measurements. A direct test of the Voss lattice would require the specified carrier and coupling.

## Observable

For each realization, the nearest-neighbor phase difference gives the velocity at the upper endpoint of the pixel pair, following the laboratory analysis script. The pixel size is 1.9465 μm. The reduced Planck constant and rubidium-87 mass are taken from the deposited code. The matrix equals the mean outer product of each velocity vector, with no subtraction of the sample mean.

To quantify the shift, retain unique position pairs with positive separation and midpoint within 8 μm of the origin. Let D be the average correlation of 34 pairs separated by 7 to less than 14 μm minus the average for 51 pairs separated by 22 to less than 34 μm. The bands are a descriptive choice informed by the profiles. D quantifies the relative strength of short- and long-separation correlations. Its sign alone cannot measure a metric, a propagation speed or a curvature.

| Scan | Preparation | Profiles | Matrices | Early time (ms) | D at 0 ms | Early D | Change ± 1 SE |
|---|---|---:|---:|---:|---:|---:|---:|
| 9185 | Homogeneous | 3,206 | 14 | 5 | −0.549 | 0.752 | 1.301 ± 0.154 |
| 10419 | Inhomogeneous, sharp edges | 3,978 | 13 | 5 | −0.452 | 1.254 | 1.706 ± 0.187 |
| 8935 | Inhomogeneous, smooth edges | 2,576 | 14 | 6 | −0.354 | 0.493 | 0.847 ± 0.129 |
| 10455 | Homogeneous, supplementary | 5,778 | 18 | 5 | −0.436 | 0.690 | 1.126 ± 0.120 |

D and its change use units of 10⁻⁸ m²/s². The smooth-edge scan has frames at 4 and 6 ms. The table uses 6 ms. Standard errors combine the two shot-level variances divided by their respective ensemble sizes, treating acquisitions at distinct times as independent. Spatial pairs within a shot stay together. Sample selection and systematic errors from imaging, calibration or quench timing fall outside that uncertainty. Alternating odd and even shot indices give a positive change in both halves of every scan.

## Reproduction

The paper's NumPy, SciPy and Matplotlib dependencies suffice. Run from the repository root.

```sh
python benchmark/reproduce.py --offline-plot
```

The offline command draws the six panels from [all 59 processed matrices](correlations.npz). Keys beginning with `C_m2_per_s2_`, `time_s_` and `z_m_` contain the matrices, time and position coordinates for each scan. Keys beginning with `score_t0_` and `score_early_` preserve the per-shot values of D for the two times in the table. The [numerical summary](summary.json) gives unrounded results, shot counts and split checks.

```sh
python benchmark/reproduce.py
```

The second command downloads 5.6 MB of source data to a temporary directory. Use `--raw-dir PATH` to keep or reuse the raw files. The script checks all four MD5 digests against the authors' Zenodo record, reconstructs each matrix, compares sample cells with explicit shot-product averages, and checks both pooled-matrix and shot-level evaluations of D.

## Attribution and reuse

The experimental data are by Mohammadamin Tajik, Philipp Schüttelkopf, Federica Cataldini, João Sabino, Frederik Møller, Si-Cong Ji and Jörg Schmiedmayer. The four original phase-profile and mean-density MATLAB files are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) from [Zenodo, version 1](https://doi.org/10.5281/zenodo.7686404).

Logan Voss adapted the deposited measurements into the benchmark matrices, descriptive statistics and figure. The original data license and attribution are given above. Changes include a Python implementation of their deposited second-moment calculation, a common figure style and a new distance-band summary. The primary study gives the physical interpretation and original analyses. [Tajik et al., PNAS 120, e2301287120 (2023)](https://doi.org/10.1073/pnas.2301287120)
