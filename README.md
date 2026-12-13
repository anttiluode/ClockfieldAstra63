# ClockfieldAstra63 — what does a vortex let a probe measure?

## What survives cancellation?

[FFT, polarity reversal and delayed probes](packets/SPLIT.md) · [Measured spectra](packets/spectrum.csv) · [Probe data](packets/delayed.csv)

At κ = 1/3, a strong paired launch leaves 95.94% of the measured squared displacement below half the carrier frequency. Only 0.86% is near twice the carrier. A later weak probe changes mainly in timing. Freezing the speed law at its background profile removes nearly all of that timing effect. The field is still ringing, so this is a transient interaction.

![Measured waveforms and timing fit](packets/split.png)

## Follow-up — can the waves feel the rotation?

**Yes, in the curved-target extension.** Two weak pulses travelled along opposite semicircles with a common background speed profile. At κ = 1/3 they nearly cancelled at the opposite receiver. The paired squared signal divided by the sum of the two single-pulse squared signals was 0.00839 on the finer nonlinear grid. The flat control gave 1.99993 on the standard grid. Increasing the launch amplitude eroded the cancellation. No Dirac operator participates. The test uses an exact winding equilibrium on an annulus and does not model the June pinning well.

[Wave experiment and derivation](packets/README.md) · [17 s linear replay](packets/interference.mp4) · [Nonlinear runs](packets/nonlinear.csv)

## First experiment — which index does a whorl carry?

**The June vortex has winding +1. Its nearest-neighbour force response has trivial rotational transport. A spinor line built from the same field gives disk index 0, while tangent transport on a sphere gives +1.** Changing only the rim can switch that integer without changing the core. This makes the old proposed equality between winding and index conditional on both the operator and its boundary.

[Derivation and limitations](DERIVATION.md) · [Native-grid and gauge controls](controls.txt) · [Disk data](disk.csv) · [Geometry sweep](geometry.csv) · [Radial spectrum](radial/README.md)

## The old question

[ClockfieldMeetsGeometricNeuron](https://github.com/anttiluode/ClockfieldMeetsGeometricNeuron/tree/0373fb800b86981ba2cc6dce27df729fc7beb609) asked whether a Dirac operator built from a whorl could recover its +1. We reran its off-centre pinned disk with the original noise seed, damping, biharmonic term and clamp. The final core minimum is at (1.575, −0.063) and the interior winding is +1. The clamp fixes the boundary winding. No flux tube was inserted by hand.

We chose a **circular Wilson mass wall** in an open square and compared its spectral asymmetry with a continuum Atiyah–Patodi–Singer (APS) disk calculation. This differs from a literal open-boundary overlap operator. The integer counts a change in negative eigenvalue count relative to a positive-mass reference. It does not count zero eigenvectors of the simulated scalar field.

| Input to the same probe | Flux in turns | Continuum APS | Lattice wall |
|---|---:|---:|---:|
| Polar rotations of original nearest-neighbour blocks | 0 | 0 | 0 |
| Normalized complex line, q=1 | 1/3 | 0 | 0 |
| Sphere tangent plane, q=2 | 2/3 | +1 | +1 |
| Conjugate field, tangent | −2/3 | −1 | −1 |
| Phase removed, tangent | 0 | 0 | 0 |
| Same core, rim amplitude 0.6, tangent | 0.3051 | 0 | 0 |
| Same core, rim amplitude 2, line | 2/3 | +1 | +1 |

The six field-derived cases agree on grids 16, 32, 64 and 96. The two main line and tangent results also agree on the unresampled 128 grid with wall radii 6 and 6.4. The native rotation test uses the analytic identity links on grid 48 after checking the actual force derivative on grid 128. Rim edits are frozen counterfactuals, not equilibria. At grid 20 the near-crossing eigenstate has 96.3% of its squared norm within 1.6 units of the wall. It is an edge state.

## Can the field itself supply the connection?

[transport.py](transport.py) checks the original force by finite differences. Its nearest-neighbour derivative is a positive scalar times the identity to relative error 3.7e−11. This particular route to a nontrivial spatial connection fails.

We then changed the interaction. Each field value determines a point on a sphere. Neighbouring points pay energy for chordal separation. The polar part of the mixed energy derivative gives a rotation between tangent planes. Computing these rotations by SVD reproduces the doubled Berry links to 9e−16 on grid 48. The factor two follows from the geometry of tangent vectors.

The continuum family in the derivation keeps the same leading second-order wave speed at every field value. Varying the target metric parameter κ predicts a first index change at **κ = 1/3** for unit rim amplitude. The numerical operator in this sweep receives only the frame-derived links. Bisection brackets the observed change:

| Grid | Lower κ | Upper κ |
|---|---:|---:|
| 24 | 0.336226 | 0.336240 |
| 48 | 0.333618 | 0.333633 |
| 80 | 0.333354 | 0.333369 |

These are finite-grid brackets, not uncertainty intervals on the continuum value. We froze the field and measured the response geometry. We have not evolved the new action or derived a spinor from its degrees of freedom.

## Reproduce

Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 were used. Run in order from this folder. CPU only. The first command after installation regenerates field.npy. The CSV files are overwritten.

```sh
python -m pip install -r requirements.txt
python experiment.py
python controls.py
python transport.py
python geometry.py
python -m unittest -v
cd radial
python audit.py
python large.py
```

[original.py](original.py) is the original MIT-licensed June solver, blob 2c8650b24733fa4e3782f012e321517235d3e8d0. [radial/vortex.py](radial/vortex.py) comes from [ClockfieldRedux](https://github.com/anttiluode/ClockfieldRedux/tree/12de9d2cd0d9057e1d73a7e1d83b132308005da7), blob d4ed30418db8d4095bc33d3db48f40a814d720f4. The two solvers describe distinct dynamics. The radial folder records the earlier spectral work separately.

## Questions for independent review

1. Reproduce the wall result with an independent regulator and the same spin structure. Compare the literal June normalization and the unit Berry normalization.
2. Test transport of actual wave packets in the new action with a fixed background maintained by a linear source. Measure path-dependent polarization before introducing any Dirac probe. Check finite wavelength and lattice dispersion against the flat-target control.
3. Derive a first-order low-energy degree of freedom from the medium, or show an obstruction. The Wilson probe here is an external instrument. Neither its Clifford matrices nor a Standard Model algebra have emerged.

The relevant prior art is [Aoki and Fukaya, Curved domain-wall fermion and its anomaly inflow](https://arxiv.org/abs/2212.11583). The question specific to this repository is which links the Clockfield supplies. No priority claim is made for the index formula, the tangent bundle geometry or the domain-wall construction.
