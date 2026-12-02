# Source models and derivation of the ring calibration

All positions, times and energies below are dimensionless. The original launch, signed frequencies, ring radius and two historical comparator values are recorded in [source_parameters.json](source_parameters.json). These values suffice to rerun the reference calculations without access to a private account.

## Provenance

The supplied *Voss–Lorentz Force Verification* companion, dated 2 December 2026, contains the analytic orbit, six interactive views and the finite-anchor test. Its “Laboratory coordinates” view plots the sum of two oppositely rotating complex amplitudes. The source treats the gyroscopic term as an added interaction. Its anchor-ring data specify 49 static anchors, radius 20, stiffness 0.9, equal modulation and zero damping. We checked the byte count and SHA-256 digest for all 34 files in its manifest. The three-dimensional phase torus and the eight-dimensional E8 projection serve different purposes in that companion. The rational-oscillator integrals have an established Fock–Darwin interpretation. [Source research Page, account access may be required](https://chatgpt.com/space/page_55398e42b3c48191b4e35c325fbb3e64) · [Drigho-Filho et al. (2017)](https://doi.org/10.1016/j.aop.2017.05.003)

| Supplied file | SHA-256 |
| --- | --- |
| Companion manifest.json | 40bb26095cb4411d88323ea59e2a1a81a0d332b1b91d509115e3bab066bd4afb |
| Companion article.md | 20c183e6e9e448d9b377556932f2cc2ded5d501ec2108189358154a7f032ae51 |
| visualizations/voss-exact-resonance.html | 253add526d91a60f2ef6eec330e368420961bd327069fbfafbc71a4de00c33cc |
| resonance_results.json | 87333659c8e4659e680a7b293e1491e23452162e4172bcce0ba74197e27d5057 |
| anchor_ring_results.json | 772a65e64114393669c315e4abbbea68ca8d82ebde5d98c48403078b789758f2 |
| *Voss Foundational Math, Locked specification 1.0.0* | 6e89499047dc0352032389af7a43934f25e8204839f324d76ead420c1cbcdb95 |

The separate 11-page locked specification defines a 32-particle damped codec model on 24 layers. Its modular routing coordinate obeys $x^3=1\pmod{x^2+x+1}$ with $x=2{,}993{,}244$ (p. 2). Its full-state return uses a retained XOR journal (pp. 9–10). The present orbit tests compare the four coordinates $(x,y,v_x,v_y)$ after uninterrupted forward physical-model evolution. The distinction between a repeating observation and full-state recovery is the methodological link to the locked specification.

## Recovering the counter-rotating modes

For $z''+i\Omega z'+kz=0$ let $S=(\Omega^2+4k)^{1/2}$ and $\omega_\pm=(S\mp\Omega)/2$. The positive magnitudes $\omega_+$ and $\omega_-$ enter with opposite signs in $z=Ae^{i\omega_+t}+Be^{-i\omega_-t}$. At $\Omega=31/20$, $k=9/10$ the specified launch $(z,\dot z)=(17/10,11i/10)$ gives $A=90/49$, $B=-67/490$. Each beat $2\pi/S$ multiplies $z$ and $\dot z$ by $e^{2\pi i9/49}$. The complete state returns after $40\pi$. The source’s strictly positive radial minimum, $1.7$, and the equal-amplitude control’s passage through the origin follow directly from the two amplitudes. [Mode figure](../figures/source_modes.png) · [Recomputed rational inputs and numerical residuals](../data/source_results.json)

## Recovering a periodic orbit of the nonlinear source ring

For the finite ring, $p_j=R(\cos(2\pi j/49),\sin(2\pi j/49))$ and $c=2kR/49$. Use $U=c\sum_j|p_j-r|$, force $-\nabla U+\Omega Jv$ and $J(v_x,v_y)=(v_y,-v_x)$. Every integrated force evaluation verifies $5<|p_j-r|<240$. At $R=20$ the source’s laboratory-time endpoint misses the initial state by 0.10490185 in Euclidean phase-space norm. The nonlinear return condition can be solved with one scalar observable. [Calculation](../code/source_return.py)

Let $P_\theta$ denote reflection about an axis of the regular polygon, and $\rho_\theta(r,v)=(P_\theta r,-P_\theta v)$. The ring potential is invariant under $P_\theta$ and $P_\theta J=-JP_\theta$. Thus $\rho_\theta$ reverses the flow. The initial state belongs to $\mathrm{Fix}(\rho_0)$. Stop at the first positive radial maximum $\tau$, found from $r\cdot v=0$ crossed downwards. If $\arg r(\tau)=\alpha=9\pi/49$, the state also belongs to $\mathrm{Fix}(\rho_\alpha)$. Uniqueness of solutions then gives $s(t+2\tau)=\rho_\alpha\rho_0 s(t)$. The product rotates both position and velocity by $2\alpha$, so $s(t+98\tau)=s(t)$. This consequence is exact whenever the stated two crossings hold.

In the harmonic problem the turning angle is $\Theta(\Omega)=\pi\omega_+/S$ for the selected launch near the reference point, where the start is a radial minimum. The derivative $-2\pi k/S^3$ is nonzero. The maximum is transverse because both mode amplitudes are nonzero and $AB<0$. The implicit function theorem therefore gives a locally unique continuation in coupling for a sufficiently small smooth perturbation of the harmonic force. At the particular finite radius $R=20$, the reported root is a numerical result. The bracket $\Omega_*\pm 10^{-5}$ gives angular errors of opposite signs, approximately $\pm3.84\times 10^{-6}$ radians. The fitted $\Omega_*=1.5505910899654$ and $98\tau=125.5844365777$ yield a full-state residual of $2.3\times10^{-12}$ with DOP853. Integrating the same parameters using RK45 gives $1.6\times10^{-10}$. Keeping the harmonic readout time with only the adjusted coupling gives a residual of 0.0882. Halving both launch position and launch velocity at the calibrated parameters gives 0.0394. [Controls and refinement tests](../data/source_results.json) · [Turning-axis scan](../data/source_axis_scan.csv)

## Why the shift scales with radius

The leading departure from the linear anchor force is $-g|z|^2z$, with $g=k/(8R^2)$. Higher isotropic force corrections enter at order $R^{-4}$ for fixed launch and $k$. The discrete angular anisotropy first enters the potential at angular order 49. Rotate $z=e^{-i\Omega t/2}u$ so that $u$ obeys $u''+(S/2)^2u+g|u|^2u=O(R^{-4})$. Substitution of $u=Ae^{iSt/2}+Be^{-iSt/2}$ shows that the two resonant Fourier coefficients of $|u|^2u$ are $A(|A|^2+2|B|^2)$ and $B(2|A|^2+|B|^2)$. Absorbing the secular terms into the phases shifts the two positive frequency magnitudes by $g(|A|^2+2|B|^2)/S$ and $g(2|A|^2+|B|^2)/S$, respectively. Dependence of the amplitudes on the small coupling change first affects these corrections at second order.

At the unperturbed point the detuning $C=9\omega_- -40\omega_+$ has derivative $\partial_\Omega C=720/49$. Setting the first-order perturbed detuning to zero gives

$$
\Omega_* - 31/20
=\frac{k(22|A|^2+71|B|^2)}{8S\,(720/49)}\frac{1}{R^2}
+O(R^{-4})
=\frac{18138719}{76832000}\frac{1}{R^2}+O(R^{-4}).
$$

Thus $R^2(\Omega_*-1.55)$ tends to $0.2360828691$ in the formal expansion of the common-active force. Numerically the scaled shifts at radii 10, 20, 40 and 80 are 0.2374984, 0.2364360, 0.2361711 and 0.2361049. The aperture imposes an upper operating radius on the literal source model. The scan uses radii 10 through 160, all within the aperture. The perturbative limit extrapolates the analytic common-active law. The source calibrations and new shooting study describe simulated orbits. [Radius scan](../data/source_radius_scan.csv) · [Shooting and asymptotic calibration figure](../figures/source_ring.png)
