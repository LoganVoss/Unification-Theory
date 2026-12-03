# One-loop geometry of the midpoint oscillator lattice

This calculation canonically quantizes the two real displacement components at each vertex of the original lattice in its co-rotating frame. The bare action, laboratory time and graph are fixed. The ground-state calculation chooses the zero-temperature co-rotating vacuum. A different state is specified for the real-time squeeze test. No gravitational field, Einstein equation or adjustable Newton constant enters the calculations.

## The microscopic functional determinant

Let $D_\mu u=(u_{i+\hat\mu}-u_i)/a$ and $M_\mu u=(u_{i+\hat\mu}+u_i)/2$. There is one oriented representation of each undirected edge. For an off-shell, slowly varying real background $u=(R,0)$, write $C=c_0^2+\lambda R^2$. Off-shell variations here measure the effective action at prescribed backgrounds. A constant nonzero $R$ is not a free solution of the rotating oscillator potential. The linear source required to define the background-field effective action does not change the Hessian. The two real fluctuations have Euclidean Hessians $-\partial_\tau^2+K_T$ and $-\partial_\tau^2+K_L$. Exact differentiation of the edge energy gives

$$
K_T=\nu^2 I+\sum_\mu[D_\mu^\top C(M_\mu R)D_\mu+
\lambda M_\mu^\top (D_\mu R)^2M_\mu],
$$
$$
K_L=K_T+2\lambda\sum_\mu[D_\mu^\top(M_\mu R)(D_\mu R)M_\mu+
M_\mu^\top(M_\mu R)(D_\mu R)D_\mu].
$$

Products between the difference and average matrices in these expressions are diagonal matrices of edge values. The second term of $K_T$ involving $D_\mu R$ and the extra terms of $K_L$ matter at spatial-gradient order. A determinant obtained by treating the carrier solely as a prescribed stiffness would miss these contributions. The one-loop term is $\Gamma_1=\hbar\sum_{\sigma=T,L}\operatorname{Tr}\log(-\partial_\tau^2+K_\sigma)/2$, up to field-independent normalization. It is a correction to the bare action. The two fluctuations are modes of the original field. No auxiliary species are introduced.

## Temporal response

On the homogeneous background the common frequency is $E_p=(\nu^2+C\kappa_p^2)^{1/2}$, with $\kappa_p^2=4a^{-2}\sum_\mu\sin^2(p_\mu a/2)$. Write $A=N a^2$ for physical area on a torus containing $N$ sites and $n=2$ for the two real components. The frozen zero-point potential per area is $n\hbar\sum_p E_p/(2A)$. For a small oscillatory $\delta C$ with Euclidean angular frequency $\omega$, expanding the log determinant through second order gives the following coefficient multiplying $\langle(\delta C)^2\rangle$ per area and Euclidean time:

$$
B_\tau(\omega)=-\frac{n\hbar}{4A}\sum_p\frac{\kappa_p^4}{E_p(4E_p^2+\omega^2)},\qquad
Z_\tau=\lim_{\omega\to0}\frac{B_\tau(\omega)-B_\tau(0)}{\omega^2}
=\frac{n\hbar}{64 A}\sum_p\frac{\kappa_p^4}{E_p^5}.
$$

The frequency integral over the product of two oscillator propagators is $[E_p(4E_p^2+\omega^2)]^{-1}$. The resulting local term is $Z_\tau(C)(\partial_\tau C)^2$, with no extra factor of one-half. The zero-mode vertex vanishes. The locality approximation requires external frequency small compared with the internal gaps. The real-time simulations below evolve the actual mode functions and require no derivative expansion. The exact frequency-dependent expression also defines a causal linear response by the usual continuation $\omega\mapsto -i(\omega_{\mathrm{real}}+i0^+)$. The two-particle threshold is $2\nu$ in the large-volume limit. This is a response of a quantized model at its own chosen cutoff.

## Spatial response

Let $R=R_0+\epsilon\cos(q x)$ with $R_0>0$, $b=2\lambda R_0$, and $d_p=2\sin(pa/2)/a$, $m_p=\cos(pa/2)$. Below, $p'=p+(q,0)$ and $d_{p_x'}=d_{p_x+q}$. The linear Fourier vertices for a radial perturbation are
$$
V_T=b(m_q d_{p_x'}d_{p_x}+d_{p_y}^2),\qquad V_L=V_T+b d_q^2.
$$
The second term follows from $d_{p_x'}m_{p_x}-m_{p_x'}d_{p_x}=d_q$. Let $F=E_{p'}$. After performing the internal temporal integral, the static radial kernel multiplying $\langle(\delta R)^2\rangle$ is
$$
B_x(q)=\frac{\hbar}{A}\sum_p\left[
\frac{n\lambda}{4E_p}(m_q^2d_{p_x}^2+d_{p_y}^2+d_q^2m_{p_x}^2)
-\frac{V_T^2+V_L^2}{8 E_pF(E_p+F)}\right].
$$
The first term is the quadratic Hessian variation and the second is the two-vertex contribution. The continuum derivative coefficient in the $C$ variable is
$$
Z_x=\lim_{q\to0}\frac{B_x(q)-B_x(0)}{b^2q^2}.
$$
The subtraction removes the bare dependence of uniform zero-point energy on $R$ and the gradient-independent terms due to the nonlinear coordinate change $C(R)$. Periodicity in the Brillouin zone permits evaluation at continuously varying external $q$ in the infinite-volume integral. The numerical grid approximates that integral. A separate finite-size test uses an allowed torus wavevector and diagonalizes the full static matrices. For space- and time-varying **orientation** additional invariants are possible. A radial background suffices for this two-coefficient test.

## The Einstein–Hilbert test

In Euclidean signature the kinetic density of the original matter waves selects $g_{\mu\nu}=\operatorname{diag}(C^2,C,C)$. Dropping surface terms on a torus gives, for a purely temporal or purely spatial variation respectively,
$$
\int\sqrt g\,R\,d^3x=
\int\left[\frac{(\partial_\tau C)^2}{2C^2}+\frac{|\nabla C|^2}{C}\right]d\tau\,d^2x .
$$
The temporal part follows using lapse $C$ and scale factor $\sqrt C$. The static part follows from $\sqrt gR=C\sqrt hR[h]-2\sqrt h\,\Delta_h C$ with $h_{ij}=C\delta_{ij}$. The second term is a divergence and $\sqrt hR[h]=-\Delta\ln C$. The expression gives two necessary tests for a pure Einstein–Hilbert term with one constant prefactor: $Z_x/(2C Z_\tau)=1$ and $C^2 Z_\tau=\mathrm{constant}$. The finite lattice violates both over the tested background range. An accidental match of the first ratio at a single stiffness has no ability to fix a constant for the whole family. The calculation allows combinations of curvature, preferred-time operators, a varying effective mass and other carrier derivative terms. On this restricted metric family a decomposition into those invariants is not unique. The test concerns the full two-derivative one-loop correction, not the absence of any curvature term in any basis.

For comparison, a continuum minimal scalar determinant regulated by a covariant proper-time cutoff samples $\mathrm{Tr}\,e^{-s(-\Delta_g+M^2)}\sim(4\pi s)^{-3/2}\int\sqrt g[1+s(R/6-M^2)+\cdots]$. In three Euclidean dimensions the curvature coefficient is linear in the proper-momentum cutoff. The microscopic calculation has a square Brillouin zone, a separate time kinetic measure, and further Hessian terms for inhomogeneous $R$. The dynamical mass of a uniform carrier in the covariant description is $M=\nu/C$. A covariant cutoff cannot determine a universal Newton constant for this fixed microscopic system. The established continuum geometry and one-loop induction argument are discussed by [Barceló, Liberati and Visser](https://arxiv.org/abs/gr-qc/0104001).

At $a=1, c_0^2=\lambda=\hbar=1, \nu=49/40$, the ratios for $C=1.25,2,4,8$ are respectively $2.2202284$, $0.7133098$, $0.3546892$ and $0.2408271$. The corresponding $C^2Z_\tau$ are $0.00647668$, $0.00658910$, $0.00604487$, $0.00505932$. The ratio crosses unity near $C=1.64141$. Doubling the quadrature grid from $96^2$ to $192^2$ and reducing the wavevector step changes the four ratios by less than $9.0\times10^{-8}$. The spacing curves compare alternative microscopic lattices with the same normalized onsite constants, not reruns of the same fixed ultraviolet model.

## Independent determinant checks

For the spatial computation, a $16\times12$ torus with $a=1$, $C=4$ was modulated by the lowest longitudinal wavevector. Direct diagonalization of both full site Hessians gave the static energy $\hbar\sum\sqrt{\lambda_i(K_\sigma)}/(2A)$. Symmetric amplitudes $\epsilon=0.08,0.04$ and extrapolation gave the kernel $0.1469450443$, compared with $0.1469450517$ from the vertex calculation. The relative difference was $5.04\times10^{-8}$.

For the temporal computation the microscopic second-order Euclidean equation at each momentum was propagated over one period at $\omega=2.45$. The positive Floquet exponent from each $2\times2$ transfer is the frequency contribution to the infinite-periodic-time log determinant. For a constant oscillator this gives $E_p$. Refining the amplitude and subdividing each period into 128 and 256 slices gave $-0.02377672687$, compared with $-0.02377672771$ from the frequency kernel. The relative difference was $3.55\times10^{-8}$. These checks verify two different response channels without invoking a gravitational solver.

## Real-time backreaction of the model's own fluctuations

Write the homogeneous mean as the two-vector $U(t)$ in rotating coordinates. Impose unit-mass canonical commutators with dimensionless effective $\hbar$. Retaining only the mean and the Gaussian fluctuation Hamiltonian gives the self-consistent one-loop equations
$$
\ddot U+[\nu^2+L(t)]U=0,\quad
L=\lambda n\hbar N^{-1}\sum_p\kappa_p^2|f_p|^2,\quad
\ddot f_p+[\nu^2+C(U)\kappa_p^2]f_p=0.
$$
The complex mode functions are normalized by $i(f_p^*\dot f_p-\dot f_p^* f_p)=1$. The full-zone sum counts the two real standing waves associated with a generic pair of opposite wavevectors, with a single count at self-conjugate momenta. The sum over the two component polarizations is $n=2$. Initially the co-rotating instantaneous vacuum has $f_p=(2E_p)^{-1/2}$ and $\dot f_p=-i E_p f_p$. The conserved rotating energy per site in this Gaussian truncation is
$$
H_{\mathrm{trunc}}=\tfrac12(|\dot U|^2+\nu^2|U|^2)
+\frac{n\hbar}{2N}\sum_p[|\dot f_p|^2+(\nu^2+C(U)\kappa_p^2)|f_p|^2].
$$
Differentiation cancels the two energy-exchange terms. Running the time-dependent mean equation resums its response. Terms higher than leading fluctuation order in $\hbar$, intermode scattering and non-Gaussian correlations are omitted. This is not an exact many-body evolution. The bare $\nu$ and the chosen state must be specified for the absolute vacuum load. Spatial rescaling and action normalization change the corresponding physical Planck scale.

The source launch gives $U=(1.7,0)$ and $\dot U=(0,2.4175)$. On $16^2$ sites with $a=1$, $\hbar=0.01$ changes $\ddot C$ at launch by $-0.05327166$ relative to the same bare classical oscillator. The maximum stiffness departure over eight beats is $0.0688270$, compared with $0.0688373$ on $24^2$ sites. Relative total energy drift is $1.12\times10^{-12}$ on $16^2$. Halving $\hbar$ from 0.002 to 0.001 changes the maximum from 0.0138935 to 0.0069544. These are weak-quantization examples in the normalized simulation.

A constant-load control fitted at launch leaves a stiffness discrepancy of 0.0177555 over eight beats. Allowing a local instantaneous vacuum load $L_{\rm ad}(U)=\lambda n\hbar N^{-1}\sum\kappa^2/(2E_p(U))$ reduces the discrepancy to 0.00116080. The larger difference from the bare classical solution therefore includes an ordinary zero-point shift of the rotating oscillator frequency. For an exact circular control within these equations, set the tangential mean velocity to $|U|\sqrt{\nu^2+L(0)}$. The mode widths, mean intensity and stiffness then stay constant. The largest measured excursion was $9.6\times10^{-13}$.

For a simple Gaussian-truncation comparison, squeeze 24 momenta per polarization with $1.5\le\kappa^2\le2.5$ by opposite real amplitudes $r=\pm0.5$. At the same means and occupations, $H_{\rm trunc}=5.1321132470$ for either state. The initial stiffness accelerations differ by $-0.00851249$. A forward position-only estimate gives $-0.00851240$. This simple pair matches energies of the truncated theory. The following two-band construction matches the exact interacting energy as well.

## Exact equal-energy quantum preparations

The initial mean acceleration of any homogeneous field satisfies the Ehrenfest equation
$$
\ddot U=-\nu^2 U-\lambda\sum_\mu\langle(M_\mu u)|D_\mu u|^2\rangle .
$$
Spatial-divergence terms cancel in the mean on the periodic lattice. For a homogeneous mean and centered Gaussian fluctuations $\xi$, the odd Gaussian moment vanishes, giving
$$
\ddot U(0)=-[\nu^2+\lambda G]U(0),\quad
G=\sum_\mu\langle|D_\mu\xi|^2\rangle .
$$
This identity at preparation time uses the full quantized quartic Hamiltonian, without evolving the state under a Gaussian closure. Define the **mean-carrier metric** by $C_{\rm mean}=c_0^2+\lambda|\langle u\rangle|^2$. Its initial acceleration is $2\lambda[|\dot U|^2-(\nu^2+\lambda G)|U|^2]$. At zero $\dot C_{\rm mean}$, its homogeneous scalar curvature is $2\ddot C_{\rm mean}/C_{\rm mean}^3$. At finite $\hbar$ this mean-field metric need not equal a dressed probe's exact propagation metric.

For each independent real Fourier oscillator of frequency $E_p$, choose centered Gaussian variances
$$
v_p=\frac{\hbar}{2E_p}[\cosh(2r_p)+s_p\sinh(2r_p)],\quad
w_p=\frac{\hbar E_p}{2}[\cosh(2r_p)-s_p\sinh(2r_p)]
$$
and symmetrized position-momentum covariance $t_p=(\hbar/2)\sqrt{1-s_p^2}\sinh(2r_p)$. Here $s_p$ is the cosine of the squeeze phase. These choices give $v_p w_p-t_p^2=\hbar^2/4$ and harmonic occupation $\sinh^2 r_p$ independent of $s_p$. Sine/cosine standing-wave partners and both polarizations get the same construction. Translation and reflection symmetry make the midpoint and difference on each edge independent centered Gaussian variables. Their component variances are $m_\mu=N^{-1}\sum_p\cos^2(p_\mu a/2)v_p$ and $d_\mu=N^{-1}\sum_p 4a^{-2}\sin^2(p_\mu a/2)v_p$. Thus the exact extra quartic energy above the quadratic expansion is
$$
H_4=\frac{\lambda n^2}{2}\sum_\mu m_\mu d_\mu,\qquad G=n\sum_\mu d_\mu .
$$

Take $16^2$ sites, $\hbar=0.01$, $a=c_0^2=\lambda=1$, and the original mean launch. Squeeze each oscillator by $r=0.5$ on the low band $0.25\le\kappa^2\le2.2$ and the high band $5.5\le\kappa^2\le8.1$ (52 and 61 momenta per polarization). All other modes are in the oscillator vacuum. Preparation A has zero phase cosine in both bands. Preparation B sets the low-band cosine to $1/2$. Vary its high-band cosine $s$ until $H_4(B)=H_4(A)$. The quadratic energies match for every $s$ by the occupation identity. $H_4(B)-H_4(A)$ is a polynomial of degree at most two in $s$. Its signs are opposite at $-1$ and 0, guaranteeing a root in this interval. The numerical root is $s=-0.64315412499$.

Both exact total energies equal 5.1401446794 per site, including $H_4=1.15532037\times10^{-5}$. The gradient variances are $G_A=0.0114133563$ and $G_B=0.00971751255$. With identical $C_{\rm mean}=3.89$ and $\dot C_{\rm mean}=0$, the full-Hamiltonian initial stiffness acceleration differs by $0.00980197691$ (B minus A), and the corresponding mean-carrier Ricci difference is $0.000333038826$. A direct tensor-product third-order Gauss–Hermite integration of the unexpanded edge energy and mean force reproduces both values to $1.2\times10^{-14}$ or better in absolute units. Higher moments of the energy distribution need not match. The operational distinction is equal **expected** total energy and equal harmonic occupations at preparation, alongside different gradient fluctuations and mean forces.

## An exact probe sum rule for the initial source

The same gradient variance has an independent operational definition. Give one co-rotating component an impulsive canonical momentum kick in a normalized real standing wave of wavevector $k$. In unit site-mass normalization, let $G_R(k,t)=(i/\hbar)\langle[u_k(t),u_k(0)]\rangle$ for positive $t$, with $[u_k,p_k]=i\hbar$. Three time derivatives of the Heisenberg coordinate give its short-time response
$$
G_R(k,t)=t-\frac{t^3}{6}K_R(k)+O(t^4),\qquad K_R(k)=\langle V''_{kk}(u)\rangle.
$$
Indeed $\ddot u_k=-\partial_k V$ commutes with the initial coordinate. Its time derivative is the negative symmetrized product of the potential Hessian with the momenta. Commuting the latter with $u_k$ selects the diagonal Hessian. This identity also follows from linear classical impulse response for an ensemble with these initial position statistics.

For one bond the full Hessian in real probe direction $w$ is
$$
C(Mu)|Dw|^2+\lambda|Mw|^2|Du|^2
       +4\lambda(Mu\cdot Mw)(Du\cdot Dw).
$$
The last term averages to zero for the translation- and reflection-symmetric preparations above. Write $m=\langle(M_\mu\xi_1)^2\rangle$, $d=\langle(D_\mu\xi_1)^2\rangle$, equal along either axis by square symmetry. Then $G=2nd$, and $m-a^2d/4$ is the one-component covariance at nearest-neighbor sites. Fourier transformation yields
$$
K_R(k)=K_R(0)+S_R\kappa_k^2,\qquad
K_R(0)=\nu^2+\lambda G,\qquad
S_R=C_{\rm mean}+n\lambda(m-a^2d/4).
$$
In particular the uniform impulse fixes the initial acceleration of the mean-carrier metric,
$$
\ddot C_{\rm mean}=2\lambda\bigl[|\dot U|^2-K_R(0)|U|^2\bigr].
$$
This relation links a measurable short-time response coefficient and the exact mean acceleration in this preparation. Measuring $S_R$ probes additional information about nearest-neighbor covariance. The Kubo expansion alone gives neither a dispersion pole nor a long-time wave speed.

The matched states have $K_R(0)=1.51203835631$ and $1.51034251255$, and $S_R=3.89059783638$ and $3.89116312185$ (A and B, respectively). Both have $C_{\rm mean}=3.89$. Thus the change in the zero-wavevector probe moment predicts the exact $0.00980197691$ acceleration contrast. To check the Hessian independently, the code displaces the means by six normalized sinusoidal profiles, integrates the original edge potential by Gaussian quadrature, and extracts its second directional derivative with two symmetric step sizes, $1/4$ and $1/8$. Richardson extrapolation cancels the quartic-polynomial truncation error. A free intercept and slope fitted to the six responses deviate by less than $3\times10^{-14}$ and $8\times10^{-15}$, respectively, from the analytic pair. The largest absolute residual among the six points is $4.6\times10^{-14}$.

## Reproduction

Run `python code/induced_action.py` and `python code/induced_match.py` from the edition root. Both programs require NumPy, SciPy and Matplotlib. The first writes the static, temporal, semiclassical and convergence data and the figures `induced_response.png` and `induced_paired.png`. The second writes `data/induced_exact_pair.json` and `figures/induced_exact_pair.png` for the exact matched-state construction. All reported quantities are from equations, deterministic calculations and specified preparations. A physical realization and measurements remain open.
