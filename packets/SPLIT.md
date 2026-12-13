# Which part of the pulse survives?

![Receiver traces](split.png)

Neon proposed separating the two components of a single pulse. The symmetry prediction held. The main escaping component was slow. A doubled carrier was a minor contribution.

## Spectrum and sign reversal

Same [annulus and receiver](README.md), κ=1/3. Measure signed displacement at the antipode for |s−π|<0.4. The primary rectangular-window FFT uses angular frequencies 2πj/(N dt), with one-sided Parseval weights and no mean removal. Bands split at 0.5, 1.5 and 2.5 times K. Resolution is about 7.85, so we report broad bands. For ε=.005, K=36, 768 angles:

| Signal | Below K/2 | Near K | Near 2K | Above or at 2.5K |
|---|---:|---:|---:|---:|
| Single, real | 95.89% | 2.69% | 0.86% | 0.55% |
| Single, imaginary | 8.14% | 90.64% | 1.14% | 0.08% |
| Paired, real | 95.94% | 2.64% | 0.86% | 0.56% |

The low band of the pair contains 97.86% under a Hann window. At K=24 and 48 it holds 90.49% and 97.50% under the original window. These are shares of squared displacement at a point, not transmitted mechanical energy. The pair's mean accounts for 65.00% in the main window. The [extended trace](late.csv) crosses through zero later. A finite-window DC bin does not establish a permanent offset.

Reflection and conjugation map one directional pulse onto the other. The largest checked discrepancy in normalized traces was below 1e−9. For independent addition the normalized paired response is 1 + coherence × cos(relative angle). Coherence alone cannot locate a frequency. Quadratic driving can create both a low component and a second harmonic. The generated field need not acquire twice the original transport angle.

Reverse the sign of the initial displacement and velocity, keeping the normalization ε positive. Half-sum and half-difference separate even and odd responses. For the strong pair, 97.09% of the even squared signal lies below K/2 and 96.47% of the odd signal is near K. Their separate norms do not have to add to that of a single sign. Raising ε from .0001 to .001 multiplies the even mean square after dividing displacement by ε by about 100. That is consistent with a quadratic term in physical displacement. See [spectrum.csv](spectrum.csv).

## Which nonlinearity matters?

The [solver](nonlinear.cpp) accepts optional arguments after the original six inputs. They specify polarity, mask, stop time, second launch time and signed probe amplitude. Mask 0 is unchanged. Mask 3 replaces W(φ) by W(z) in the kinetic metric, keeping the spatial speed profile on the background. This also removes the derivative J from the velocity-square term. H and the nonlinear target geometry remain. Masks 1 and 2 are diagnostic term deletions only.

| Mask | Change | Strong paired ratio at 768 |
|---|---|---:|
| 0 | Full model | 0.38312 |
| 1 | Freeze W coefficient alone | 0.25494 |
| 2 | Remove J alone | 0.02655 |
| 3 | Both changes | 0.00820 |

The original weak ratio was 0.00839. The clock feedback is important. These interventions do not prove a unique perturbative source or identify the slow component as the sole mediator.

## Does a later pulse notice?

Send a paired write pulse of either sign. Inject another paired displacement at the source, without changing backward velocity, at the nearest step to delay d. Its amplitude is ±0.00001 per direction. Subtract the negative-probe detector trace from the positive one and divide by twice the probe amplitude. This measures a central difference of the response with respect to the probe, cancelling the write-only signal. Repeat with a negligible 1e−10 write for the reference b. Average the two write signs before subtracting b to form the even change Δ. In the window |s−d−π|<0.4 fit Δ ≈ −lag × db/ds by least squares. Report 1−squared residual / squared change without subtracting a mean.

| Delay | Lag, ε=.005 | Lag, ε=.0025 | Fraction explained at .005 |
|---|---:|---:|---:|
| 1 | +0.003102 | +0.000776 | 93.7% |
| 2 | +0.001136 | +0.000282 | 94.4% |
| 4 | −0.000593 | −0.000149 | 83.6% |

All times in s units, 768 angles. Positive means later. This is a waveform fit, not a direct measurement of front velocity. The last two lags are sub-step estimates. Compare both grids in [delayed.csv](delayed.csv). Mask 3 leaves a relative even waveform change below 0.00002 at all three delays on the fine grid. At delay 1 the full model gives 0.12755. The 4-unit probe launches after the first receiver window, but waves can still travel and reflect in the clamped domain. No parameters were trained. Evidence for lasting plasticity would require eliminating free waves and retaining a change in response.

## Reproduction

Run in this directory with NumPy, Python 3, g++ and Matplotlib for the figure. The scripts rebuild the executable, so run sequentially.

```sh
python split.py
python delayed.py
python readout.py
python plot_split.py
python -m unittest -v
```

Local NPZ files hold normalized traces for the polarity runs and physical displacements for the delayed runs. The committed tables summarize them. These checks are exploratory and use one source location, one detector and a symmetric background.
