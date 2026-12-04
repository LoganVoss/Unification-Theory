# Independent scalar and gauge matter with a relational clock

The scalar lives on vertices. Gauge potentials live on edges, with observable electric momentum and magnetic flux around plaquettes. An additional conservative spring penalizes differences between the logarithms of their propagation coefficients. Its stiffness is a hypothesis of this extension. The simulation describes homogeneous geometry in model units.

## Reproduce

From the repository root run `python research/v3/matter/verify_matter.py` in the environment defined by the repository requirements. It uses NumPy, SciPy and Matplotlib and writes these records relative to the script.

| File | Measurement |
| --- | --- |
| `data/locking_sweep.csv` | Seven stiffness settings, sampled maximum speed error, rigorous all-time bound, energy drift and clock intervals |
| `data/clock_trace.csv` | Two operational proper-time estimates at the same rotor angles for stiffness 64, with carrier coefficient and instantaneous cone mismatch |
| `data/spatial_checks.csv` | Direct periodic gradient and curl calculations at five resolutions, transverse residuals and continuum discretization error |
| `data/checks.json` | Constants, unlocked control, checks at equal rotor reading under two different lapse functions and quadrature refinement |
| `figures/matter_clocks.png` | Cone-speed bound and relative clock accumulation for the published runs |

The finite dynamics integrates one scalar normal mode and one transverse Maxwell normal mode. Spatial homogeneity makes the mode reduction exact within this constructed Hamiltonian. The array size for that run is 256 cells per axis with spacing 0.25 and integer wave indices (11,7,−4). Mode amplitudes use unit spatial mean-square basis normalization. The position-space incidence check uses separate arrays from 8 to 32 cells per axis.

Initial coordinates are X = 1.2, q = log(1 + X²), U = 0.18, A = 0.45 and rotor angle zero. The conjugate momenta are −0.18, 0.21, 0.19, −0.12 and 1.36, respectively. Initial clock integrals start at zero. Every stiffness uses this identical initial state. DOP853 integrates the canonical equations over 12 Hamiltonian-time units, with relative tolerance 3×10⁻¹¹ and absolute tolerance 3×10⁻¹³. The primary output uses 7,201 sample points. The gauge clock is obtained by unwrapping the phase of the integrated transverse gauge mode. The rotor reading uses the separately integrated rotor angle. Both readings use the scalar spatial calibration. The program tests energy drift, reparameterization, interval quadrature, cone bounds and discrete operators.

There are no laboratory measurements in this directory. A spatially local medium would need its own regularity assumptions and measurements. The paper states separate local and homogeneous energy bounds.
