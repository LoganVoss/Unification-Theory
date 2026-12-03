# A local evolution law before taking a continuum limit

All equations below follow from the co-rotating Cartesian oscillator variables and the edge potential of the original manuscript. The launch uses normalized units, unit site inertia, $c_0^2=\lambda=1$, and $\nu=49/40$.

## Exact finite-lattice balance

Write $d=u_j-u_i$, $m=(u_i+u_j)/2$, $C_i=c_0^2+\lambda|u_i|^2$ and $C_m=c_0^2+\lambda|m|^2$. The force on the first site of an edge is $f_i=C_m d/a^2-\lambda m|d|^2/(2a^2)$. Each site has onsite acceleration $-\nu^2u_i$. The positive site energy, with half each edge assigned to each endpoint, is

$$
e_i=(|\dot u_i|^2+\nu^2|u_i|^2)/2+\frac{1}{4a^2}\sum_{j\sim i}C_m|d|^2 .
$$

Set $\Delta_a h_i=a^{-2}\sum_{j\sim i}(h_j-h_i)$. The energy-density normalization is per site, or per unit of a constant lattice-cell quadrature weight. On every nonlinear trajectory the scalar controlling the continuum propagation metric obeys

$$
\boxed{\ddot C_i-\tfrac12\Delta_a(C^2)_i+4\nu^2(C_i-c_0^2)
=4\lambda e_i-\frac{\lambda}{a^2}\sum_{j\sim i}(3C_m-c_0^2)|d|^2.}
$$

Differentiate $C_i$ twice in time. One edge contributes $2\lambda u_i\cdot f_i$. The identities $2u_i\cdot d=|u_j|^2-|u_i|^2-|d|^2$, $u_i\cdot m=|m|^2-(|u_j|^2-|u_i|^2)/4$, and $C_m+\lambda|d|^2/4=(C_i+C_j)/2$ reduce its contribution to

$$
\frac{C_j^2-C_i^2}{2a^2}-\frac{\lambda}{a^2}(2C_m-c_0^2)|d|^2 .
$$

Replacing the remaining kinetic term using $e_i$ gives the boxed identity. Summation on a periodic graph cancels the discrete Laplacian. Set $Z=\sum_i(C_i-c_0^2)$, $E=\sum_i e_i$, $V_2=\sum_{ij}c_0^2|d|^2/(2a^2)$ and $V_4=\sum_{ij}\lambda|m|^2|d|^2/(2a^2)$, counting each edge once. One obtains the independent global virial identity $\ddot Z+4\nu^2 Z=4\lambda E-8\lambda V_2-12\lambda V_4$. The local equation retains the internal state through the site energy and strain. Position, velocity and force uniquely determine both sources.

For smooth fields and $a\to0$ at fixed coordinates, the outgoing edge sum yields $2(3C-c_0^2)|\nabla u|^2$. Thus
$$
\ddot C-\nabla\!\cdot(C\nabla C)+4\nu^2(C-c_0^2)=4\lambda e-2\lambda(3C-c_0^2)|\nabla u|^2.
$$
The principal part and its coefficient follow from the same edge force as the matter waves. The long-wavelength metric with the normalization fixed by the microscopic inertia is $g=\mathrm{diag}(-C^2,C,C)$. For the Ricci convention $R_{ij}=\partial_k\Gamma^k_{ij}-\partial_j\Gamma^k_{ik}+\Gamma^k_{ij}\Gamma^l_{kl}-\Gamma^l_{ik}\Gamma^k_{jl}$, contraction of its connection curvature gives
$$
\mathcal R=2\ddot C/C^3-5\dot C^2/(2C^4)-3\Delta C/C^2+|\nabla C|^2/C^3.
$$
The [symbolic calculation](../code/feedback_ricci.py) evaluates the identity for arbitrary positive $C(t,x,y)$; its symbolic residual is [zero](../data/feedback_ricci.json).

## Two preparations of a single field

Prepare a uniform radius $R=2$ on a square torus of side 12. A uniform reference has $u_i=R$, $\dot u_i=0$. It evolves as $R\cos(\nu t)$ in the rotating frame. Write $C_*=c_0^2+\lambda R^2$. All three preparations have the same original metric coordinate and its first time derivative, $C_i=C_*$ and $\dot C_i=0$.

The phase-displacement preparation G has $u_i=R e^{i\theta_i}$ and $\dot u_i=0$. The phase-velocity preparation K has $u_i=R$ and $\dot u_i=iR\omega_i$. Use the finite-angle rule
$$
\omega_i^2=a^{-2}\sum_{j\sim i}C_m(1-\cos\delta_{ij}),\quad
\delta_{ij}=\theta_j-\theta_i,\quad
C_m=c_0^2+\lambda R^2\cos^2(\delta_{ij}/2).
$$
It makes the two energies equal at every site. Choose the phase texture as the sum of two identical compact radial patches centered at $(3,6)$ and $(9,6)$. Each contributes $0.8[1-r^2/4]_+^6$ at distance $r$. The K velocities have opposite signs on the two halves of the torus. This gives zero integrated angular charge for both preparations. All initial conditions use the original oscillator field.

Let $S=\ddot C-\ddot C_{\rm unloaded}$. Projection of one edge force gives the exact finite-lattice sources
$$
S_{K,i}=2\lambda R^2\omega_i^2,\qquad
S_{G,i}=-\frac{2\lambda R^2}{a^2}\sum_{j\sim i}(2C_m-c_0^2)(1-\cos\delta_{ij}).
$$
The smooth phase texture has $S_K\to2\lambda R^2 C_*|\nabla\theta|^2$ and $S_G\to-2\lambda R^2(C_*+\lambda R^2)|\nabla\theta|^2$. Thus $S_G/S_K\to-9/5$ wherever the limiting gradient is nonzero. The area-integrated ratio has the same limit and avoids dividing by zero on unexcited sites. A common energy density cannot determine this metric's acceleration. A different theory with stresses can also distinguish the preparations. This experiment tests the stated coefficient and force law.

A 2D Cartesian velocity-Verlet integrator evolves all three preparations without using the metric equation as an update rule. Independent readout of $\ddot C$ uses direct samples of $C(t)$ and fourth-order centered differentiation with sample lag $h=0.01$. Time reversal for G and conjugated time reversal for K imply even $C(t)$ for this launch. Consequently $[-2C(2h)+32C(h)-30C(0)]/(12h^2)$ needs only nonnegative times. At launch the spatial metric gradients and $\dot C$ vanish, even for the phase-textured preparation, so the continuum Ricci readout reduces to $2\ddot C/C_*^3$. On finite grids this is the reconstructed continuum metric's curvature at the prepared instant.

| Resolution | $-\sum S_G/\sum S_K$ | Relative spatial $L^2$ error in both source fields | Ricci from K at $(3.5,6)$ | Ricci from G |
|---:|---:|---:|---:|---:|
| 24 × 24 | 1.7963982 | 0.402825 | 0.173164 | −0.847896 |
| 48 × 48 | 1.7989589 | 0.108408 | 0.255131 | −0.996337 |
| 96 × 96 | 1.7997337 | 0.028629 | 0.281679 | −1.044632 |
| 192 × 192 | 1.7999330 | 0.007257 | 0.288830 | −1.057661 |

The $72^2$ nonlinear time series gives $+0.274492$ and $-1.031541$ by the temporal curvature readout. The relative $L^2$ error of the two reconstructed acceleration sources against the full finite-grid analytic prediction was $3.72\times10^{-6}$. At $t=0.15$, changes relative to the unloaded trajectory at the marked site are $+0.27257$ and $-0.39667$. The finite-amplitude evolutions check the boxed balance at 23 sampled times up through $t=0.44$ for every site and preparation. The largest absolute local residual is $2.16\times10^{-12}$. The largest residual of the per-site mean virial is $8.89\times10^{-15}$. The calculation through $t=0.45$ has relative energy drift $2.98\times10^{-7}$ for $\Delta t=0.000625$. A doubled timestep gives $1.19\times10^{-6}$. An independent DOP853 integration at $24^2$ agrees with the Verlet $C_i$ endpoint at $t=0.06$ to $1.15\times10^{-7}$ maximum absolute difference. [Simulation and figure](../code/feedback_response.py) · [Complete record](../data/feedback_summary.json) · [Time trace](../data/feedback_trace.csv) · [Spatial refinement](../data/feedback_refinement.csv) · [Spatial maps](../data/feedback_fields.npz)

## A signal through the generated coefficient

For continuum rays in laboratory time use $\mathscr H=\sqrt C|p|$. Then $\dot{\boldsymbol x}=\sqrt C\,\boldsymbol n$ and $\dot{\boldsymbol n}=-(I-\boldsymbol n\boldsymbol n^T)\nabla\sqrt C$ for $\boldsymbol n=p/|p|$. Launch along $+x$ at $(3,6+1/3)$ in both inhomogeneous preparations. Because the initial speed is uniform and the initial time derivative vanishes, the leading angle in radians is
$$
\alpha(t)=-\frac{\partial_y S(\boldsymbol x_0)}{12\sqrt{C_*}}t^3+O(t^4).
$$
The unloaded preparation has zero angle throughout. The simulation reconstructs $\sqrt C$ from the evolved oscillator fields. It computes a periodic fourth-order spatial derivative, bilinearly interpolates the speed and gradients at each ray location and integrates the ray equations using RK4 and linear temporal interpolation. The rays are predictions of the eikonal description. A finite packet test further requires $1/L_{\rm bg},\;\nu/\sqrt C,\;1/(\sqrt C\,T_{\rm bg})\ll k\ll 1/a$ and sufficient extent to define a wavelength. The fixed continuum preparation allows this hierarchy in a joint mesh/wavelength limit. A single 72-site axis provides a finite resolution experiment.

At $72^2$ the cubic coefficients of the velocity and phase preparations are $-2.61148$ and $+4.69805$. At $t=0.01$, numerical $\alpha/t^3$ gives $-2.56748$ and $+4.62208$. The angles at $t=0.10$ are $-0.00179508$ and $+0.00351301$ radians. At $t=0.30$ the lateral displacements relative to the straight unloaded ray are $-0.00137424$ and $+0.00550818$. Halving the temporal step changes the angles over the entire run by less than $7.24\times10^{-7}$ radians. Higher-order evolution can change the sign of an angle later in the run. The $-9/5$ ratio is a continuum prediction for the launch coefficients. [Ray solver](../code/feedback_rays.py) · [Ray results](../data/feedback_rays.json) · [Ray traces](../data/feedback_rays.csv)

## Reproduce

From the study root, in the same NumPy, SciPy, Matplotlib and SymPy environment as the manuscript, run:

```sh
python code/feedback_response.py
python code/feedback_rays.py
python code/feedback_ricci.py
```

The spatial ray refinement holds the oscillator timestep at 0.000625 and the ray sampling interval at 0.0025. At resolutions 36, 72 and 144 per axis, the initial cubic coefficients are respectively (−1.2356, 2.2189), (−2.6115, 4.6980) and (−2.9720, 5.3489). Differentiating the prescribed continuum bump at the emitter gives the limiting pair (−3.08498, 5.55296). At all three resolutions the two rays bend oppositely at time 0.10. The 36-site velocity ray has a positive net lateral displacement by time 0.30, whereas the two finer meshes give a negative displacement. The higher-order, longer-time offsets remain more sensitive to spatial resolution than the initial bending sign.
