# One field, several geometries

## 1. A restricted obstruction to a native square root

Complexify the two real perturbations about a constant broken-symmetry vacuum. The gapless phase and gapped amplitude have, in a suitable basis, the second-order spatial symbol

    H(k) = c² |k|² I₂ + diag(M²,0),    M² > 0.

For the Redux model c²=(1+t)⁻⁵ and M²=2μ²/(1+t)⁴. For the June homogeneous, undamped, second-order truncation c²=(1+τβ)² and M²=2β at vacuum β. A fixed nonzero biharmonic term already obstructs an exact first-order square by degree.

Suppose a translation-invariant self-adjoint first-order local square root acts on just these two complexified components. Write D(k)=A k₁+B k₂+C. Matching the quadratic and linear terms forces A²=B²=c²I, {A,B}=0, {A,C}={B,C}=0. Hence C² commutes with A and B. They generate the full two by two complex matrix algebra, so C² is scalar. It cannot equal diag(M²,0). This obstruction already occurs in a homogeneous patch. It rules out that specific minimal construction. Auxiliary fields, projected blocks, nonlocal roots and low-energy band crossings are different questions.

## 2. Metric data leave the probe undetermined

With Hermitian Pauli matrices, let D_A=−i σ·(∂−iA) and D_c=√c D_A √c for positive speed c. The principal commutator with a smooth scalar multiplier g is

    [D_c,g] = −i c σ·∇g.

The norm of this local symbol sees optical length ds/c, independently of A. Likewise the double commutator [[−c²Δ,g],h]=−2c² ∇g·∇h. These are local identities. A boundary projection may restrict the algebra preserving a Dirac domain. We do not infer a global Connes distance on the APS disk. At finite dimension positive invertible congruence preserves inertia, and controls.py tests this with the June speed. The speed alone cannot fix the observed integer.

Write z=√κ φ and s=(1,z)/√(1+|z|²). In our sign convention

    A = Im(s† ds) = κ Im(φ* dφ)/(1+κ|φ|²).
    U_ij = exp(−i q arg(1+κ φ_i* φ_j)).

Here U transports a charged component from j back to i. This specifies the sign convention for the line or its dual. The June expression Im(φ* dφ)/(1+τ|φ|²) is A/τ for κ=τ. At τ=0.5 it is exactly 2A. Omitting that factor changes the answer. Noninteger q in crossings.csv interpolates smooth potentials in this fixed chart, not arbitrary powers of compact links after a gauge transform. The gauge check acts on finished links.

For boundary φ=b exp(iθ) with phase winding n, the disk flux in turns is

    α = ∮ q A/(2π) = q n κ b²/(1+κ b²).

Stokes applies in one regular chart, including at a zero of φ. With the bounding spin structure the edge momenta in units of inverse radius are j+1/2−α, j integer. Off half integers the regularized sign sum is 1−2 frac(1/2−α), by the Hurwitz zeta value ζ(0,a)=1/2−a. In the corresponding APS convention the index is α−η/2=floor(α+1/2). At an exact crossing specify the kernel convention separately. This derivation assumes the usual product collar or its smooth deformation with the same tangential spectrum. The finite Wilson wall has regulator corrections. See [Aoki and Fukaya](https://arxiv.org/abs/2212.11583).

For n=1 and b=1 the line crosses at κ=1, the tangent probe at κ=1/3. Neither crossing needs a moving core. In the separate Redux family one may choose κ=τ and b²=μ²/λ. Then its p=5 radial tail coefficient equals 6α_line−2, simply by eliminating t. The tower cutoff is α_line=1/3 and is neither index threshold. Sharing a parameter does not identify the mechanisms.

## 3. What the local interaction supplies

Take the June force at fixed velocity. For two neighbouring unclamped sites the 2 by 2 real Jacobian block from j to i is

    ∂a_i/∂φ_j = [W_i/dx² + 8 μ_bih/dx⁴] I₂ .

The first term comes from W_i Δ. Squaring the five-point stencil gives coefficient −8 on each nearest neighbour. The onsite derivative of W need not be scalar, but it does not enter this block. Sitewise orthogonal frame changes transform the polar rotations as links. Hence the trivial rotations found here stay flat around closed loops even in rotated frames. This test is specific to the nearest-neighbour channel. It does not exclude other phases from band projection, time-dependent polarization, longer paths or nonlinearity. The original code uses dx=16/128 even though endpoint-inclusive coordinates have spacing 16/127. We preserve that convention in the force check.

Now choose a different spatial energy. With N(z)=(2 Re z,2 Im z,1−|z|²)/(1+|z|²), each bond costs

    E_ij = (1−N_i·N_j)/(4κ).

The κ→0 limit is |φ_i−φ_j|²/2. The normalized tangent frame E_i consists of the two Cartesian derivatives of N with respect to Re z and Im z multiplied by (1+|z|²)/2. Minus the mixed Hessian is E_iᵀ E_j times positive scale factors. For nearby points with N_i·N_j>0 the polar factor is a proper rotation. To see the doubling, set M=E_iᵀ E_j. Direct expansion gives

    M11 + M22 + i(M21−M12) = 2(1+z_i z_j*)²/[(1+|z_i|²)(1+|z_j|²)].

Its phase is exactly U_ij with q=2. The code computes the polar factor using SVD first. It rejects nonpositive determinants. No fit to the index is involved. At κ=0 use constant frames. This rotation concerns the target tangent plane, distinct from the spatial spin connection of the disk.

A dynamical completion with h=(1+κ|φ|²)⁻² and W=(1+τ|φ|²)² has density

    L = h |∂t φ|²/(2W) − h |∇φ|²/2 − V(φ,x).

Its principal linearized equation is (h/W) ∂t² δφ − h Δ δφ plus lower derivatives. Thus c²=W for every κ at fixed background. The gradient energy follows from the bond above. V and possible linear holding sources have no mixed spatial derivatives. This conservative comparison omits the June damping and fourth-order regulator. It is not a claim of equivalent nonlinear dynamics or equal dispersion at lattice wavelengths.

## 4. Regulator and checks

In lattice units H=σ₃ D_W, diagonal (2+m_i)σ₃ and forward hop −σ₃(I−σ_j) U/2 along axis j, plus the adjoint return. Missing outer neighbours are zero. m_i is negative inside the circle and positive outside. We compare N₋(wall)−N₋(positive mass). The reference has exactly one negative eigenvalue per site in total. The Hermitian part of D_W for positive mass is strictly positive by the covariant Wilson term. Switching off hopping continuously keeps it invertible, ending at sitewise ±(2+m).

Block Gaussian congruence reduces H row by row to Hermitian Schur pivots. Their negative counts add by Sylvester inertia. A tiny pivot triggers failure, not an index assignment. The pivot margin is not a global eigenvalue gap. Dense diagonalization, link gauge changes, conjugation, positive speed weighting, grid and mass scans are independent checks of different parts of the implementation. Bisection brackets a sign change, without excluding additional crossings. The wall is at 6.4 by default so that the original clamp at 6 supplies a collar. Native-grid results at 6 are also provided. Flux in CSV files sums the elementary squares over the whole open mesh. In the continuum the exterior is flat with constant rim modulus. Polygon and mesh errors at finite spacing can move a crossing.

The wall has a spinor Hilbert space supplied by the experimenter. A nonzero integer diagnoses this probe and its coupling. It cannot by itself establish emergent chiral matter, identify a memory register or validate a spectral action for particle physics.
