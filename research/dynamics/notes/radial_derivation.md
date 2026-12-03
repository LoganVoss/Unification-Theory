# The induced metric as a dynamical variable

The following results refer to the original midpoint interaction. Time, carrier amplitude and length are in the normalized units of that model. The continuum theory keeps the leading spatial-gradient term of the rotating-frame square lattice. The homogeneous and alternating-stripe calculations below use exact finite-lattice invariant sectors.

## Exact continuum variable change

Write the complex field as $u=r e^{i\theta}$, set $c=c_0^2>0$, $D=\lambda r^2$, $C=c+D$, and assume $\lambda>0$. The original Lagrangian density is $(|u_t|^2-C|\nabla u|^2-\nu^2|u|^2)/2$. On the open set $r>0$ this gives

$$
\mathcal L=\frac{C_t^2-C|\nabla C|^2}{8\lambda D}
-\frac{\nu^2D}{2\lambda}
+\frac{D}{2\lambda}(\theta_t^2-C|\nabla\theta|^2).
$$

This action uses the two original field coordinates. The independently propagating phase has the same characteristic cone as the radial coordinate. The Cartesian principal symbol fixes $g_{\mu\nu}=\mathrm{diag}(-C^2,C,C)$ for the given normalization, with $\sqrt{-g}=C^2$ and $\sqrt{-g}g^{\mu\nu}=\mathrm{diag}(-1,C,C)$. Changing to the phase variable introduces its explicit weight $D/\lambda$ in the action. A measurement of ray directions alone fixes only a conformal class.

Direct Euler–Lagrange variation yields

$$
C_{tt}-C\Delta C-\frac{C_t^2-c|\nabla C|^2}{2D}+2\nu^2D
=2D\left[\theta_t^2-(C+D)|\nabla\theta|^2\right],
\qquad
\partial_t(D\theta_t)-\nabla\cdot(CD\nabla\theta)=0 .
$$

The temporal and spatial phase-gradient terms contribute to the radial acceleration with different signs. The canonical Hamiltonian density in this chart is
$2\lambda D p_C^2+\lambda p_\theta^2/(2D)+C|\nabla C|^2/(8\lambda D)+\nu^2D/(2\lambda)+CD|\nabla\theta|^2/(2\lambda)$.
Its kinetic and potential contributions are nonnegative. The acoustic lapse and scale factor obey $N=C$, $b=\sqrt C$ in the laboratory chart. Varying a new lapse independently would change the variational problem. A separately postulated gravitational kinetic term would also change it. The supplied code symbolically varies the continuum action in two space dimensions and tests both resulting equations.

## Source-free homogeneous first integral

For a uniform rotating-frame oscillator, $E=(|\dot u|^2+\nu^2|u|^2)/2$ and $J=\operatorname{Im}(\bar u\dot u)$ are constants. The radial variable satisfies $\ddot r+\nu^2r=J^2/r^3$ on $r>0$. It is a member of the known Ermakov–Pinney family. Multiplying out the radial energy gives

$$
\dot D^2=8\lambda E D-4\nu^2D^2-4\lambda^2J^2,
\qquad \ddot D+4\nu^2D=4\lambda E .
$$

The second equation follows directly from the Cartesian equation and remains regular at $u=0$. Set $d\tau=Cdt$ and $H=d\log b/d\tau=\dot C/(2C^2)$ to obtain

$$
H^2=\frac{2\lambda ED-\nu^2D^2-\lambda^2J^2}{C^4}.
$$

This energy integral has a Friedmann-like form. The laboratory dynamics requires initial data satisfying the integral. At turning points the squared first-order equation alone does not fix which smooth continuation occurs; the second-order equation does. For $c=\lambda=1$ and the balanced seed $u=2\cos(\nu t)$, the chart for $\theta$ degenerates at $u=0$, while $C=1$ and $R=16\nu^2=24.01$ there. For the reference launch the residual of the squared first integral stays below $4.3\times10^{-14}$ on 801 samples per beat.

## A closed metric–intensity law at finite wave amplitude

On the exact stripe subspace of the even square lattice write $u_{nm}=X+(-1)^n W$, $Q=4/a^2$, $M=\lambda|W|^2$, and now $D=\lambda|X|^2$. The positive energies of the microscopic model give
$\ddot X+\alpha X=0$, $\ddot W+\beta W=0$, where
$\alpha=\nu^2+QM$ and $\beta=\nu^2+Q(c+D)$.
All horizontal edge midpoints equal $X$. For finite $W$, $C=c+D$ here denotes the horizontal bond stiffness. The homogeneous metric interpretation of all long-wavelength probe directions pertains to the uniform background; arbitrary perturbations about a large staggered field need a new linearization.

For any complex amplitude $X$ evolving with real $\alpha(t)$, the three bilinears $|X|^2$, $\operatorname{Re}(\bar X\dot X)$ and $|\dot X|^2$ close under differentiation. Eliminating the latter two yields the regular equations

$$
D^{(3)}+4\alpha\dot D+2Q\dot M D=0,\qquad
M^{(3)}+4\beta\dot M+2Q\dot D M=0 .
$$

They propagate through $D=0$ and $M=0$. Physical initial data are bilinears of a complex launch, or satisfy the associated positivity and charge constraints. For example,
$2D\ddot D-\dot D^2+4\alpha D^2=4\lambda^2J_X^2$ with $J_X=\operatorname{Im}(\bar X\dot X)$; exchange $D,\alpha$ for $M,\beta$ for the second invariant. Independent initial phases and the signs of the angular charges are invisible to intensities. The energy per site has a division-free expression,

$$
4\lambda E_{\rm tot}=\ddot D+\ddot M+4\nu^2(D+M)+4QcM+6QDM .
$$

The code propagates the original complex amplitudes and the six real intensity derivatives with independent right-hand sides. At $Q=1.5996851486$ and $\nu=49/40$, a charged launch uses $(X,\dot X,W,\dot W)=(1.7,2.4175i,0.28+0.11i,-0.09+0.21i)$. Over ten reference beats the largest coefficient discrepancy is $3.17\times10^{-11}$, while loading changes $C$ by as much as $0.6081$ relative to the same unforced carrier. The real launch $(2,0,0.12,0.38)$ crosses $X=0$ ten times. The corresponding discrepancy is $2.39\times10^{-11}$ and the loading shift reaches $2.7591$. The largest relative energy drift in either study is $6.13\times10^{-13}$. The six-state discrepancies and tolerance refinements are included in the [summary](../data/radial_summary.json).

## Null focusing and a transfer-matrix prediction

Use the homogeneous acoustic metric, a spatially flat FLRW metric in two spatial dimensions, and the sign convention in which $R_{\tau\tau}=-2b''/b$. A prime in this subsection denotes proper time $\tau$. The conserved magnitude of the null ray's spatial momentum is $P=b^2|d\mathbf{x}/ds|$ for affine parameter $s$. Hence $d\tau/ds=P/b$. If $b$ is bounded above and below by positive constants and the laboratory solution exists for all $t$, $s$ extends indefinitely both ways. The same reasoning applies to a timelike geodesic with $(d\tau/ds)^2=1+P^2/b^2$. The homogeneous geometry is causally geodesically complete on an unbounded time axis.

Direct differentiation of $g$ gives $R_{\mu\nu}k^\mu k^\nu=-(P/b)^2H'$ along a null ray. Over one period $T$,

$$
\int_{s(0)}^{s(T)}R_{\mu\nu}k^\mu k^\nu\,ds
=-P\int\frac{H'}b d\tau
=-P\int\frac{H^2}b d\tau
=-P\int_0^T\frac{\dot C^2}{4C^{7/2}}dt .
$$

Integration by parts removes the equal-endpoint term $[H/b]$. Every nonconstant smooth periodic $C$ gives a strictly negative result. The circular control has exactly zero contraction. Averaged-null-energy obstructions for nonsingular periodic flat Friedmann metrics are established in cosmology. Here the normalization, per-cycle value and relation to microscopic modes are determined by the oscillator action. [Burwig and Easson, affine ANEC in Friedmann cosmology (2026)](https://arxiv.org/abs/2605.18965) The sign is invariant under a positive rescaling of the affine normalization, while the numerical value scales with $P$. If Einstein's equation with a positive Newton constant held for this effective metric, the null projection would require matter violating the null energy condition somewhere on the cycle. The cosmological-constant term drops out of the null projection. The original field has positive mechanical energy, and the metric dynamics is a distinct scalar constitutive response. This test rules out the specific Einstein-plus-NEC assignment, not all gravitational theories or all stress tensors.

In the single transverse screen direction the Jacobi equation is $j_{ss}+R_{\mu\nu}k^\mu k^\nu j=0$. Neighboring coordinate-parallel rays give the positive solution $j_1=b$. A second solution is $j_2=b\int ds/b^2=(b/P)\int\sqrt C\,dt$. At a cycle turning point $db/ds=0$, the one-period transfer matrix on $(j,j_s)$ is

$$
\begin{pmatrix}
1 & (C(0)/P)\int_0^T\sqrt C\,dt\\
0 & 1
\end{pmatrix}.
$$

The diagonal eigenvalues are one. Repeating the cycle accumulates a separation linear in the number of cycles when the incident ray has a transverse tilt. The integral on the upper right is the same radial-clock ray displacement tested with a wave packet in Edition I, multiplied by a known conversion. A flat control also has free-drift shear; evidence for a curved metric requires the measured $C(t)$ and its focusing pattern, rather than a nonzero off-diagonal entry by itself.

| Normalized launch, $P=1$ | $\int R_{kk}ds$ per beat | $\int\sqrt C dt$ | Predicted off-diagonal entry | Max error in integrated 2×2 map |
| --- | ---: | ---: | ---: | ---: |
| Reference | −0.00280546 | 5.37035644 | 20.89068655 | $1.25\times10^{-12}$ |
| Balanced | −0.52524160 | 4.30234054 | 21.51170271 | $1.42\times10^{-11}$ |
| Circular at reference energy | 0 | 5.37476305 | 23.60752181 | $2.14\times10^{-14}$ |

The symbolic check computes Ricci from the connection of the laboratory metric; the independent ODE propagates the screen Jacobi matrix with this contraction in affine normalization $P=1$. Adaptive quadrature separately evaluates the contraction and its negative-square identity. These calculations use only the original oscillator parameters, plus the finite stripe settings given above. The results are conditional mathematical predictions.

[Radial equation background, E. Pinney, Proc. AMS 1, 681 (1950)](https://doi.org/10.1090/S0002-9939-1950-0037979-4) · [Congruence focusing background, A. Raychaudhuri, Phys. Rev. 98, 1123 (1955)](https://doi.org/10.1103/PhysRev.98.1123) · [Reproduction program](../code/radial.py)
