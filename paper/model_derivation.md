# A reciprocal medium built from planar oscillators

Technical derivation and reproduction guide for the graph extension. All parameters, times, wavenumbers and energies below use the normalized units of the manuscript. The four numerical experiments use synthetic fields.

## 1. Local mechanics

At each site of a periodic square graph place a two-component real coordinate, written as a complex number $z_i$. Each undirected edge is included once. Write $d_{ij}=z_j-z_i$, $m_{ij}=(z_i+z_j)/2$, and choose

$$
C(m)=c_0^2+\lambda |m|^2,\qquad
U_{ij}=\frac{C(m_{ij})}{2a^2}|d_{ij}|^2 .
$$

Here $a$ is a fixed graph-to-coordinate conversion, $c_0^2>0$, and $\lambda\ge0$. This constitutive law is an explicit assumption of the extension. Direct and midpoint forces can be varied independently in the derivation. The forces from one edge on the two sites are

$$
f_i=+\frac{C(m)}{a^2}d-\frac{\lambda}{2a^2}m|d|^2,
\qquad
f_j=-\frac{C(m)}{a^2}d-\frac{\lambda}{2a^2}m|d|^2 .
$$

The common term is the reciprocal force on the local average coordinate. Translation in field space need not be a symmetry. The full Lagrangian is

$$
L=\sum_i \left[\tfrac12|\dot z_i|^2+
\tfrac{\Omega}{2}\operatorname{Im}(\bar z_i\dot z_i)
-\tfrac k2|z_i|^2\right]-\sum_{ij}U_{ij}.
$$

Thus $\ddot z_i+i\Omega\dot z_i+kz_i=\sum_{j\sim i}f_i^{(ij)}$. Each uniform field $z_i=Z(t)$ exactly reproduces the isolated source equation. Time-translation invariance gives the positive laboratory energy $E=\sum_i(|\dot z_i|^2+k|z_i|^2)/2+\sum U_{ij}$. For a finite graph with $k>0$, a finite-energy level bounds every coordinate and velocity. The smooth polynomial ordinary differential equations then have global solutions. This statement is specific to fixed finite graphs. The construction prescribes a clock, a graph, its coordination and spatial dimension.

The rotation $u_i=e^{i\Omega t/2}z_i$ leaves the edge energies invariant. The kinetic and gyroscopic terms combine into an ordinary kinetic term with onsite frequency $\nu=\sqrt{k+\Omega^2/4}$. The conserved rotating energy is $H_u=\sum_i(|\dot u_i|^2+\nu^2|u_i|^2)/2+\sum U_{ij}$. Its relation to the laboratory energy is $H_u=E+(\Omega/2)L_c$, with total canonical angular momentum $L_c=\sum_i\operatorname{Im}(\bar u_i\dot u_i)$.

## 2. Continuum metric and inverse relation

The leading continuum Lagrangian density in rotating coordinates is

$$
\mathcal L=\tfrac12|\partial_t u|^2-\tfrac12\nu^2|u|^2
-\tfrac12 C(u)|\nabla u|^2 .
$$

The two-component Euler–Lagrange equation reads

$$
u_{tt}+\nu^2u-\nabla\cdot[C(u)\nabla u]+\lambda u|\nabla u|^2=0.
$$

On any smooth solution the principal symbol of the linearized equation is proportional to the identity in component space. Spatial gradients can mix components in terms with fewer derivatives. For a uniform background the linearized lattice equation is exact at first order in amplitude,

$$
\delta\ddot u+\nu^2\delta u-C(t)\Delta_a\delta u=0.
$$

The square-lattice dispersion variable for a Fourier mode is $\kappa^2=4[\sin^2(k_xa/2)+\sin^2(k_ya/2)]/a^2$. For long wavelengths the normalized quadratic action fixes the densitized inverse metric $\sqrt{-g}\,g^{\mu\nu}=\operatorname{diag}(-1,C,C)$, with

$$
ds^2=-C^2dt^2+C(dx^2+dy^2),\quad \sqrt{-g}=C^2,\quad
(\Box_g-\nu^2/C^2)\delta u=0.
$$

Both components propagate on this metric. The mass term as written applies to a uniform carrier. The characteristics have coordinate speed $\sqrt C$. The proper time and scale factor of the homogeneous metric are $d\tau=C\,dt$ and $b=\sqrt C$. In the signature $(-,+,+)$, $R=4\partial_\tau H+6H^2$ with $H=(\partial_\tau b)/b$. Substitution gives

$$
R=\frac{2\ddot C}{C^3}-\frac{5\dot C^2}{2C^4}.
$$

The normalization of the inertial kinetic term and the chosen field variables fix this representative; ray trajectories alone determine only its conformal class. The continuum field is gapped. Following its rays with a packet requires frequencies high compared with the gap and modulation rate and wavevectors small compared with the inverse lattice spacing.

For $Z=Ae^{i\omega_st}+Be^{-i\omega_ft}$ the geometry is controlled by $C=\bar C+2\lambda\operatorname{Re}(A\bar B e^{2i\nu t})$, with $\bar C=c_0^2+\lambda(|A|^2+|B|^2)$ and $2\nu=\omega_s+\omega_f$. This periodic coefficient survives detuning of the ratio $\omega_s/\omega_f$. In particular a periodic geometry does not imply a closed oriented orbit. A constant common phase rotates the orbit invisibly to $C$. Conjugating the solution and reversing $\Omega$ also preserves $C$. For calibrated $c_0^2,\lambda>0$, the unordered amplitudes follow from the extrema,

$$
\{|A|,|B|\}=\left\{
\frac{\sqrt{C_{\max}-c_0^2}\;\pm\;\sqrt{C_{\min}-c_0^2}}{2\sqrt\lambda}
\right\}.
$$

A single-mode control with amplitude $\sqrt{|A|^2+|B|^2}$ has the same mean stiffness as the reference and zero curvature. All released numerical results use $c_0^2=\lambda=1$, $\Omega=31/20$, $k=9/10$ and $\nu=49/40$.

## 3. An inaccessible instability and a surviving band

A phase translation makes $C=\bar C(1+h\cos 2\nu t)$ with $|h|<1$. Introducing $x=\nu t$ and $s=\bar C\kappa^2/\nu^2$ gives a Mathieu equation

$$
y_{xx}+[1+s+s h\cos(2x)]y=0 .
$$

In the standard spectral notation $-y''+2q\cos(2x)y=\alpha y$, one has $q=-sh/2$ and $\alpha=1+s$. On the interval $[0,\pi]$ with antiperiodic boundary conditions, the upper edge of the first instability gap is the second eigenvalue. On the trial space spanned by $\sin x$ and $\cos x$ the two Rayleigh eigenvalues are $1-q$ and $1+q$. The min–max principle therefore bounds the upper edge by $1+|q|$. For $s>0$, $1+s>1+|q|$, excluding the entire first gap. At $s=0$ the modulation vanishes identically. This proof applies to any admissible positive single-harmonic stiffness of this form.

The next instability gap lies between the Mathieu characteristic curves $b_2(q)$ and $a_2(q)$. The independent time-domain criterion integrates two solutions over $x\in[0,\pi]$ from the identity matrix. With $M$ the resulting monodromy matrix, the growth rate per laboratory time unit is $\gamma=(\nu/\pi)\operatorname{arcosh}(|\operatorname{tr}M|/2)$ inside a gap and zero in a stable band. The proof and numerics concern linear amplitude growth. A finite periodic device admits only its discrete wavevectors, so observing a band requires at least one allowed wavevector within its interval.

| Launch | $h$ | $s$ interval | $\kappa$ interval | Peak $\gamma$ |
|---|---:|---:|---:|---:|
| Reference, $A=90/49$, $B=-67/490$ | −0.114357 | 2.997552–3.012313 | 1.011985–1.014473 | 0.00225651 |
| Balanced, $A=B=1$ | 0.666667 | 2.921303–3.484008 | 1.208826–1.320125 | 0.08102434 |

The growth-rate peak was located by bounded scalar optimization inside each spectrally determined interval. The largest discrepancy between the spectral and independent time-domain edges was $3.4\times10^{-11}$ in $s$. The compact full scan lists $s$, the growth exponent, the discriminant and the equal-mean single-mode control. The reference growth corresponds to roughly 173 beat periods for a factor $e$ in linear amplitude. Loss at or above the small-signal growth rate can erase the signal. For the balanced case this timescale is about 4.81 beats. Background on the ordinary differential equation is available from the [NIST Digital Library of Mathematical Functions](https://dlmf.nist.gov/28.17). The linearization construction has established precedent in [Barceló, Liberati and Visser](https://arxiv.org/abs/gr-qc/0104001).

## 4. Exact backreaction benchmark

In an even row direction take $u_{mn}=X(t)+(-1)^m W(t)$. For horizontal edges $m_{ij}=X$ and $d_{ij}=\pm2W$. Vertical differences vanish. Thus the invariant stripe subspace yields

$$
\ddot X=-(\nu^2+\kappa^2\lambda |W|^2)X,\qquad
\ddot W=-[\nu^2+\kappa^2(c_0^2+\lambda|X|^2)]W,
\qquad \kappa^2=4/a^2 .
$$

The real balanced launch closes on real $X,W$. Define per-site $E_X=(\dot X^2+\nu^2 X^2)/2$ and $E_W=[\dot W^2+(\nu^2+\kappa^2 C(X))W^2]/2$, assigning interaction energy to the stripe. Differentiation yields $\dot E_W=\lambda\kappa^2 X\dot X W^2=-\dot E_X$. The total is positive and constant. With $\kappa=1.26478660$, $a=1.58129442$, $X(0)=2,\dot X(0)=0,W(0)=0.01,\dot W(0)=0.0316551581$, the stripe fraction rises from 0.03251% to a sampled maximum of 14.94766% at 16.87 beat periods in a 34-beat run. A one-way model that prescribes $X=2\cos\nu t$ extrapolates to 445.17 times the entire initial energy at the endpoint. The reciprocal system's maximum relative energy drift was $1.62\times10^{-12}$. Direct endpoint forces on a 6-by-4 periodic graph agreed with the reduced right-hand side to $1.2\times10^{-15}$ on 13 snapshots. This computational test uses a short-wavelength stripe and the exact lattice equations. It addresses reciprocal mechanics independently of the continuum limit.

## 5. Recovering the carrier from a second field mode

The inverse test measures two real solutions of the linearized equation at calibrated $\kappa=0.78$. Time is sampled 200 times per beat for eight beats, starting with $(y,\dot y)=(1,0)$ and $(0,\nu)$. The estimator receives their displacements. It fits $C(t)=\theta_0+\theta_c\cos(2\nu t)+\theta_s\sin(2\nu t)$ using known $\nu$. For a centered integration window with $w=w'=0$ at its ends, two integrations by parts give

$$
\kappa^2\int yw\,[1,\cos(2\nu t),\sin(2\nu t)]\,dt\;\boldsymbol\theta
=-\int y(w''+\nu^2w)\,dt.
$$

Each of 46 windows carries $w=(1-\xi^2)^3$ with normalized half-width 70 samples. Window centers are spaced by 32 samples. Composite Simpson quadrature followed by linear least squares uses 92 equations for three unknowns. An established use of weak-form regression in dynamical systems is described by [Bortz, Messenger and Dukic (2023)](https://doi.org/10.1007/s11538-023-01208-6). The overlap makes the window residuals correlated. Uncertainty was therefore measured across independent simulated noise draws. Two hundred independent Gaussian trials at each of 0.1%, 1% and 5% noise add a fixed fraction of each individual noiseless channel's RMS displacement. One noiseless reconstruction quantifies quadrature error. The seed was 490031. The underlying dynamics and harmonic family are correctly specified in this synthetic experiment.

At 1% noise, the empirical 2.5th and 97.5th percentiles for the recovered smaller amplitude were [0.1352485, 0.1382372] and for the larger amplitude [1.8363898, 1.8370534]. The true values are 0.1367347 and 1.8367347. These ranges characterize repeated synthetic observations with the stated noise distribution. To test prediction, the first 1% realization was used without selection. A wave at $\kappa=1.37$, with initial $(0.8,-0.35)$, was withheld and propagated over six beats. Its RMS prediction error divided by the generating trajectory's RMS was 0.1165% for the fitted time-dependent model and 6.3099% for the constant-stiffness model fitted to the same training data. The withheld trajectory uses the same physical model and does not constitute external replication. A discrepancy in a real device could instead arise from unknown coupling, loss, clock jitter or misspecified dispersion.

## 6. Measuring the continuum characteristics with a lattice packet

The gapped lattice-mode frequencies satisfy $\omega^2=\nu^2+C\kappa^2$ for frozen $C$. Along a lattice axis the frozen group speed is

$$
v_g=\frac{C\sin(ka)}{a\sqrt{\nu^2+4C\sin^2(ka/2)/a^2}}.
$$

The limit $k\to\infty$, $ka\to0$ resolves both the mass scale and the lattice. The numerical test uses a periodic length $L=16\pi$. For central $k=8,16,32,64$ the number of sites is $8k^2$ in the selected direction. A Gaussian Fourier packet with spectral RMS width parameter 0.5 is represented by 33 modes at spacing $1/8$. The initial complex velocities select the right-moving branch of the instantaneous dispersion. Each retained Fourier mode follows the time-dependent lattice equation without a frozen-coefficient approximation. From Fourier amplitudes $f_j$, the packet center is the phase of $\sum_j f_j\bar f_{j+1}$ divided by $\Delta k$. This expression is the first circular moment of $|u|^2$ on the periodic domain. The amplitude of this moment has no bearing on the extraction if it remains nonzero.

During one beat the continuum ray travels 5.37035644. The measured packet-centroid lags are 7.9021%, 1.9899%, 0.49834% and 0.12464%. Along this refinement sequence the observed orders are 1.990, 1.997, and 1.999, consistent with corrections in $(ka)^2$ and $k^{-2}$. A static control compared the same numerical propagation to the exact complex exponential for each Fourier mode. The largest resulting centroid discrepancy was $6.3\times10^{-11}$. This is a controlled simulation of wave propagation in the model. A different packet, finite detector bandwidth or unresolved lattice spacing would change finite-wavelength lags.

## Reproduction and records

Run all three commands from the repository root in a Python environment with NumPy, SciPy and Matplotlib.

```sh
python code/model_study.py
python code/model_packets.py
python code/model_inverse.py
```

The first command computes the [geometry](../data/model_geometry.csv), two [reference](../data/model_band_reference.csv) and [balanced](../data/model_band_balanced.csv) stability curves, and the [finite-amplitude stripe evolution](../data/model_stripe.csv). The [model summary](../data/model_summary.json) includes parameters and convergence checks. The packet test writes its [position series](../data/model_packets.csv) and [refinement record](../data/model_packets_summary.json). The inverse test records its [training trajectory](../data/model_inverse_training.csv), [held-out prediction](../data/model_inverse_heldout.csv), [individual noise trials](../data/model_inverse_trials.csv) and [percentiles](../data/model_inverse_summary.json). Each program regenerates its corresponding paper figures.
