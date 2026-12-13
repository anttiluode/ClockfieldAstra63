# Do the waves see the connection?

[Watch the linear replay](interference.mp4) · [Linear measurements](linear.csv) · [Nonlinear measurements](nonlinear.csv)

Two components of a field carry a signed polarization. Launch identical, initially real pulses from the same point in opposite directions and compare the two real components at the antipode. The relative rotation is visible in the waves themselves. In this example the two pulses can nearly cancel even though each arrives strongly on its own.

**Scope.** This tests the modified action in the parent directory. We replaced the off-centre June configuration with a centred, exact winding solution that works for every target curvature. An annulus samples its exterior. The simulation includes radial motion and diffraction but excludes the core. There is no Wilson matrix, inserted phase link, imposed polarization turn or external drive after launch. The choice of geometry is deliberate. This is a demonstration of the proposed mechanism, not evidence that the old flat PDE spontaneously acquired it.

## Prediction before interpreting the detector

Use a complex coordinate φ for two real fields, no potential, and the density

    L = h |φ_t|²/(2W) − h |∇φ|²/2
    h = (1 + κ |φ|²)⁻²,   W = (1 + |φ|²)².

The speed parameter τ is set to 1 in these units. Use y=log r, angular coordinate θ and s=2t. Clamp the ends y=±L to the static background z=exp(y+iwθ), w=±1. It solves the full static equation because z_yy+z_θθ=0 and z_y²+z_θ²=0. The domain spans y in [−1.2,1.2] unless indicated. Its optical line element in s units is

    dℓ² = sech²(y) (dy² + dθ²).

The stationary speed profile at y=0 allows circular rays, with travel time π to the opposite side. The two-dimensional pulse is free to spread off that circle. At unit radius the target tangent connection integrates to ±2π w κ/(1+κ) on the two paths. Their difference is

    Δ = 4π w κ/(1+κ)  (mod 2π).

This gives 0 at κ=0, π at κ=1/3, −2π/3 at κ=1/2 for w=1 and 0 again at κ=1. The wrapped polarization alone cannot distinguish a whole turn from zero. The disk index in the parent project requires additional information. The coincidence at κ=1/3 follows from the same chosen geometry, not an independent discovery of a quantized transition. The interference varies continuously.

## Equations actually integrated

Write B=|φ|², H=2κ/(1+κB), J=2/(1+B). Varying both kinetic and gradient weights gives

    φ_ss = W/(4 exp(2y)) [φ_yy + φ_θθ − H conj(φ) (φ_y² + φ_θ²)]
           + (H+J) conj(φ) φ_s² .

The squares inside the complex products are ordinary complex squares. Expanding about z with φ=z+η gives

    η_ss = cosh²(y) [η_yy + η_θθ − 4κ exp(2y)/(1+κ exp(2y)) (η_y + iw η_θ)].

This retains the first derivative responsible for the polarization change. The leading speed is identical for all κ on z. For finite disturbances the instantaneous W also responds to the wave. The flat control is the same conservative family at κ=0, not the historical damped fourth-order solver.

The launch profile is exp(−K y²/2) times a Gaussian of angular width 0.16 times cos(Kθ), centred at zero. Initial s velocity is minus or plus the θ derivative. The paired run uses twice the displacement and zero initial velocity. These are approximate directional packets. No directional or phase filtering is applied on arrival.

* **Python** propagates the linear PDE with centred radial differences, angular Fourier modes through K+40 and leapfrog time steps. The initial envelope is periodized and peak normalized. Reversing the initial velocity conjugates the initial Fourier coefficients because the displacement coefficients are real and even. The time recurrence for each angular mode is real. This permits reading both launches from one solution without assuming their final relative angle.
* **C++** runs three independent full nonlinear evolutions for each case. It uses periodic fourth-order angular differences, second-order radial differences and a centred second time derivative. The velocity square uses a backward first difference after initialization, so accuracy can fall to first order in time at finite amplitude. Derivatives of z are analytic so the background has no discretization drift. The cross terms with η are retained. The radial grid has 97 points at 512 angles and 145 at 768. No rotation or geometric phase formula enters this executable.

## Detector and results

At y=0 and θ=π, collect complex deviations p, m and pair during |s−π|<0.40. The angle is arg Σ p conj(m), using both physical components, with coherence |Σ p conj(m)|/(‖p‖ ‖m‖). The paired response is R=‖pair‖²/(‖p‖²+‖m‖²). The unit is squared field displacement at one point integrated over a window. This does not measure total energy loss. The interference can be destructive at a point while bright lobes persist beside it. In the linear solver the pair equals p+m, so R and the angle are related. In the nonlinear solver the pair is measured separately. The departure column is ‖pair−p−m‖/(‖p‖+‖m‖).

| κ | Geometric angle | Linear K=36 | Nonlinear, ε=0.0001, 512 angles | Nonlinear R |
|---|---:|---:|---:|---:|
| 0 | 0° | 0° | −0.001° | 1.99993 |
| 1/3 | ±180° | −177.93° | −177.95° | 0.00835 |
| 1/2 | −120° | −117.75° | −117.84° | 0.53926 |
| 1 | 0° | −0.016° | −0.050° | 1.97238 |
| 1/2, reversed winding | +120° | +117.75° | +117.84° | 0.53926 |

* At κ=1/2 the linear angular error drops from 8.08° to 3.53°, 2.25° and 1.22° for K=12,24,36,60. The transverse width shrinks with K. This is a packet family, not a pure frequency sweep. Halving dy at K=36 shifts the angle by 0.044°. Widening L to 1.6 changes it by 0.025°.
* At κ=1/3, R rises from 0.00835 to 0.02765 to 0.38164 as ε goes from 0.0001 to 0.001 to 0.005. At 768 angles the endpoint values are 0.00839 and 0.38312. At the strongest launch coherence falls to 0.661 on the finer grid, while departure from independent addition is under 0.005. This suggests changes to the individual pulses dominate the loss of cancellation. It does not isolate a unique cause.
* These are deterministic discretization checks. The clamped annulus, short window and chosen winding solution leave arbitrary paths, core scattering and long-time stability open.

## Reproduce from this directory

Requires Python with NumPy. The independent solver needs g++ with C++17. The optional movie uses matplotlib and FFmpeg and about 400 MB of temporary disk.

```sh
python packets.py
python check_nonlinear.py
python -m unittest -v
python movie.py
```

The movie shows linear K=36 solutions. Both panels use the same brightness transform |p+m|^0.55 and display a cropped physical plane. The receiver traces show |p+m|². Playback slows during arrival and holds the final frame. The traces come from every simulation step, not just displayed frames.
