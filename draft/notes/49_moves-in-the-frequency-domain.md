# The frame/torus moves in the frequency domain — diagonalizing the squiggle

> **Verified** (`toy(79,3)` for the torus; `GL₂(Z)` + complex-CF sampling for the frame).
> Pins the "squiggling" navigation moves spectrally, tying them to the frequency-domain
> work: the finite μ₆ per-point DFT ([48](48_mu6-dft-bridges-per-point-to-sextic.md)), the
> Hecke-angle equidistribution ([46](46_effective-equidistribution-rate.md)/[47](47_sextic-twist-harmonics.md)),
> and the toral entropy ([24](24_regulator-is-toral-entropy.md)). Runnable:
> [49_code/move_spectra.py](49_code/move_spectra.py).

## The question

The frame (the `D₆` star `τ/σ`, the CM actions `[ω]/[−1]`, the CF-tree descent) and the
torus (multiply-by-`U`) moves trace paths that **squiggle**. To analyze them in the
frequency domain we first pin down what each move *is* spectrally. The answer: every
**linear** move is diagonal in its eigenbasis, and the **eigenvalue modulus** sorts the
moves into three classes — with the CF-tree descent the one non-linear exception.

## The spectral classification

| class | move | spectrum | behaviour |
|---|---|---|---|
| **root of unity** `\|λ\|=1` | `D₆` star `τ` (`τ⁶=I`), `σ`; CM units `[ω]`, `[−1]` | 6th / 2nd roots of unity | **periodic** — closes up, no squiggle |
| **`\|λ\|=√p`** | torus Frobenius `U=π` | `π, π̄` (each ×2), `arg=±163°` | **elliptic rotation** — equidistributes |
| **hyperbolic** | torus Pell `U=1+ζ₁₂` | `√ε, 1/√ε` (each ×2), `ε=2+√3` | **expanding/contracting** |

Verified on `toy(79,3)` (`π=−7+3ω`, `p=79`): the `D₆`/CM generators are `GL₂(Z)` matrices
of finite order (`τ⁶=I`, all `|λ|=1`); the 4×4 torus `U=π` has all four `|λ|=√79=8.888`
with `arg=±163°`; the 4×4 Pell `U=1+ζ₁₂` has `|λ|∈{0.518, 0.518, 1.932, 1.932}` and norm 1.

## What each class says — and where it was already quantified

- **Roots of unity (`D₆` star, CM units).** Finite order ⇒ the orbit is periodic; there is
  no squiggle to pin. The frequency content is the finite μ₆ character spectrum — exactly
  the per-point μ₆ DFT of note 48 (the projection channels = the sextic harmonics). Pinned.

- **`|λ|=√p` (the Frobenius torus move).** `U=π` acts on each Fourier block as rotation by
  `arg(π)` with expansion `√p`. The squiggle is that rotation; `arg(π)=163°` **is** the
  Hecke angle `θ_p` of notes 46/47, so iterating/varying it equidistributes at the ERH
  `1/√N` rate, with the sextic μ₆ symmetry of note 47. The "arithmetic squiggle" is a
  pinned equidistributing rotation.

- **Hyperbolic (the Pell torus move).** `U=1+ζ₁₂` is a norm-1 unit with two expanding and
  two contracting eigendirections (`√ε, 1/√ε`). Its squiggle is a hyperbolic toral
  automorphism, and the topological **entropy** `Σ_{|λ|>1} log|λ| = 2·log√ε = log ε =
  log(2+√3) = 1.31696` is the **regulator** of `Q(√3)` — exactly note 24. The "dynamical
  squiggle" is pinned by the entropy.

So the linear navigation decomposes spectrally into a finite periodic part (μ₆), an
arithmetic rotation (Frobenius → Hecke equidistribution), and a hyperbolic part (Pell →
regulator). Each flavour's squiggle was already measured elsewhere; diagonalizing the
generators is what unifies them into one frequency-domain picture.

## The one nonlinear move: the CF-tree descent

Appending a canonical Eisenstein digit is **not** a single linear operator — it is a
sequence of `GL₂(Z[ω])` digit-generators (the complex continued fraction), so it has no
eigenvalue to diagonalize. Its frequency-domain home is instead the **transfer operator**
of the complex CF. Sampling 15 822 digits over random coprime directions, the digit process
has a **stationary measure** — heavy-tailed, peaked at the small Eisenstein digits
(`±(1−ω)≈4.8%`, `0≈4.3%`, `±2`, `±2ω`, …), with mean word length `≈3.96` and no single digit
above `10%`. That invariant measure, together with the transfer operator's spectral gap
(exponential mixing), is the "pin" for this move — a *statistical* frequency-domain object
rather than an eigenvalue.

## Takeaway for the frequency-domain program

Before doing Fourier analysis along the moves, this fixes the dictionary:

- the **periodic** moves (μ₆) contribute discrete lines (note 48's DFT channels);
- the **Frobenius** move contributes a single rotation frequency `arg(π)`, whose statistics
  are the Hecke spectrum (notes 46/47);
- the **Pell** move contributes a hyperbolic pair, whose rate is the regulator (note 24);
- the **CF descent** is the continuous/mixing part — a transfer-operator spectrum, not a
  line.

Only the CF descent is "irreducibly squiggly"; everything else is a pinned eigenvalue. The
natural next step on this line is the complex-CF transfer operator itself (its leading
eigenvalue = the digit entropy, its spectral gap = the mixing rate) — the one piece here
left as a sampled measure rather than a computed spectrum.

**Done in [50](50_cf-transfer-operator-and-frame-depth.md):** the transfer-operator growth
constants, measured and tied to `frame.py`'s encoding — `Frame.depth=Θ(log N(v))` (typical
`0.49 log N`, Lévy constant `c≈2.04`; worst case `≤0.76 log N`). The slowest CF digit's unit
is `ε=2+√3` (step-spectral-radius `√ε`) — **the same unit as the Pell torus move above**, so
`eis_canon` and `torus.py` share the regulator `log(2+√3)` as their extremal constant.

## Reproducible example

```python
import math, numpy as np
from draft import Curve
from draft.torus import Z12, ONE12, ZETA12, _det4

# class 1: D_6 star / CM units are roots of unity (finite order)
tau = np.array([[0, 1], [-1, 1]])
assert np.allclose(np.linalg.matrix_power(tau, 6), np.eye(2))               # tau^6 = I
assert all(abs(abs(z) - 1) < 1e-9 for z in np.linalg.eigvals(tau.astype(complex)))

E = Curve.toy(79, 3); p = E.p
# class 2: Frobenius U=pi, all |lambda| = sqrt(p) (rotation by the Hecke angle)
e_pi = np.linalg.eigvals(np.array(Z12.from_omega(E.pi.a, E.pi.b).mul_matrix(), dtype=complex))
assert all(abs(abs(z) - math.sqrt(p)) < 1e-6 for z in e_pi)
# class 3: Pell U=1+zeta_12, hyperbolic, entropy = regulator of Q(sqrt3)
Pell = (ONE12 + ZETA12).mul_matrix(); assert _det4(Pell) == 1
e = np.linalg.eigvals(np.array(Pell, dtype=complex))
assert abs(sum(math.log(abs(z)) for z in e if abs(z) > 1) - math.log(2 + math.sqrt(3))) < 1e-6
print("moves diagonalize: root-of-unity (D_6/CM) / sqrt(p) (Frobenius) / hyperbolic (Pell=regulator)")
```
