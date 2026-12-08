# The missing half is a Galois degeneracy — the torus frequency domain is `Gal(Q(ζ₁₂)/Q)`

> **Synthesis** (verified, `toy(79,3)`; [52_code/missing_half_is_galois_degeneracy.py](52_code/missing_half_is_galois_degeneracy.py)).
> The **archimedean/torus** companion to note
> [51](51_three-transforms-and-the-leftover-frequency.md) (the mod-`ℓ` transforms and the
> dlog as the leftover order-`ℓ` frequency). Answers the question the whole saga opened
> with — note [28](28_missing-half-expert-question.md)'s *missing half* — and places notes
> [24](24_regulator-is-toral-entropy.md)/[29](29_quarter-turn-twist-is-the-coupling.md)/[49](49_moves-in-the-frequency-domain.md)
> in one picture.

## The reframe

The rank-4 torus is `Z[ζ₁₂]`. Its frequency domain is indexed by the **4 complex
embeddings** (two conjugate pairs = 2 archimedean places; conjugation is `σ₁₁`) — the
four primitive 12th roots — permuted by

```
Gal(Q(ζ₁₂)/Q) = (Z/12)* = {1, 5, 7, 11} ≅ (Z/2)².
```

A move `U∈Z[ζ₁₂]` acts on the torus with the four eigenvalues `{σ_k(U)}`, `k∈(Z/12)*`. The
three order-2 subgroups fix the three quadratic subfields — and those **are the three
threads of this investigation**:

| subgroup | fixed subfield | the thread |
|---|---|---|
| `{1,7}` | `Q(√−3)=Q(ω)` | CM units μ₆ (frame, note 48); Frobenius angle, Hecke equidistribution (notes 23–25, 46–47) |
| `{1,5}` | `Q(√−1)=Q(i)` | the `i` — quarter-turn `J` / quartic twist / the crossing: note 28's **missing half**, note 29's `iπ` |
| `{1,11}` | `Q(√3)` | the real unit `ε=2+√3`: regulator = toral entropy (note 24) = worst-case CF rate (notes 49/50) |

## The missing half, pinned

A move that lies in a quadratic subfield is **fixed by that subgroup**, so its four
eigenvalues collapse to **two** (each doubled) — a degenerate spectrum whose degeneracy
names the subfield. The Frobenius move is such a move:

- **`π∈Q(ω)`** is `σ₇`-fixed, so its torus spectrum is `√p·e^{±iθ}` each **doubled** (verified:
  2 distinct eigenvalues on `toy(79,3)`, `θ=163°`). The 4-dimensional torus representation
  is therefore **two identical `π`-blocks = `E×E`**, which is exactly why the torus emits
  only counts / `(#E)²` (note 28). **The missing half is this `σ₇`-degeneracy** — the half
  `π` cannot see is the `σ₇`-anti-invariant `i`-direction.

- **`i=ζ₁₂³`** is `σ₅`-fixed with eigenvalues `±i`, and it **swaps the two `Z[ω]`-blocks**
  (`i·1=i`, `i·i=−1`) — the off-diagonal crossing, i.e. the Weil-pairing arrow / the
  quarter-turn `J` of note 29.

- **`iπ`** lies in **no** quadratic subfield (`σ₇` sends `i→−i`), so its spectrum is **four
  distinct** eigenvalues (verified; `arg=±73°,±107°`, `N(iπ)=p²`). This is note 29's
  **quartic twist `Jπ`**, char poly `(X²+π²)(X²+π̄²)`, `det=p²` — the genuine abelian
  surface that **resolves** the degenerate `E×E`.

So the missing half was never a hole in the data. It is the Galois degeneracy of the
Frobenius move — and multiplying by the `i`-crossing (the quartic twist) is exactly what
lifts it. `π` is blind to `i` because `π∈Q(ω)` and `σ₇` fixes `Q(ω)` while negating `i`;
`iπ` is not, so it sees all four embeddings.

## The grand picture

Everything studied is one subfield's contribution to `Z[ζ₁₂]`, and `Gal(Q(ζ₁₂)/Q)=(Z/2)²`
is the organizing symmetry of the torus frequency domain:

- **`Q(√−3)` (CM).** The direction the curve actually *is* — μ₆ on the frame (note 48), the
  Frobenius angle and its Hecke/ERH equidistribution (notes 23–25, 46–47), the sextic
  character (note 47). This is the thread we exhausted.
- **`Q(√−1)` (the `i`).** The crossing between the two `Z[ω]`-blocks — note 28's missing
  half, realized as the quartic twist `iπ` (note 29). The move that **lifts the
  degeneracy** and is the symplectic/Weil arrow.
- **`Q(√3)` (the real unit).** The hyperbolic/dynamical direction — the Pell unit `ε=2+√3`
  (note 49), whose regulator `log ε=1.31696` is the toral entropy (note 24) *and* the
  worst-case CF/frame-depth rate (notes 49/50).

And this dovetails with note 51's mod-`ℓ` synthesis: note 51 shows the three *transforms*
diagonalize finite abelian actions and leave the dlog as the order-`ℓ` frequency
(archimedean-independent); this note shows the three *subfields* organize the torus's
archimedean spectrum, with the Frobenius degeneracy = the missing half. The two together:
on the mod-`ℓ` side the leftover is the dlog; on the archimedean/torus side the "leftover"
`π` cannot see is the `i`-direction — and unlike the dlog, that one **is** recovered
*spectrally*: the quartic twist `iπ` lifts the eigenvalue degeneracy (2 doubled → 4
distinct) and names the genuine abelian surface. This is a **structural/spectral**
recovery, not an operational one — the point-level `G₁↔G₂` crossing stays ECDLP-grade
(note 29's forward encoder = ECDLP, note 32's no-efficient-evaluator).

## Tie to `draft/`

- `curve.torus()` builds `Torus(Z12.from_omega(π.a, π.b))` — the `σ₇`-degenerate (doubled)
  move; `Torus.fix_order` giving `(#E)²` (note 28) is that degeneracy.
- the `i`-crossing is `Z12(0,0,0,1)`; `iπ` (its product with the above) is the quartic twist
  whose `Eis` structure note 29 already carries (`Eis.mul_matrix`, the `J`).
- The degeneracy test is cheap and exact: a torus move `U` is "pure" (lives in a quadratic
  subfield, emits a doubled/degenerate spectrum) iff it is fixed by one of the three
  Galois involutions — computable directly from `U.c` via the four embeddings `σ_k`.

## Reproducible example

```python
import cmath, math
from draft import Curve
from draft.torus import Z12

PLACES = [1, 5, 7, 11]                                      # (Z/12)* = Gal(Q(zeta12)/Q)
emb = lambda U: [sum(U.c[j] * cmath.exp(2j*math.pi*(k*j)/12) for j in range(4)) for k in PLACES]
ndist = lambda e: len({(round(v.real, 4), round(v.imag, 4)) for v in e})

E = Curve.toy(79, 3); pi, p = E.pi, E.p
Upi = Z12.from_omega(pi.a, pi.b); I = Z12(0, 0, 0, 1); iPi = I * Upi
assert ndist(emb(Upi)) == 2     # pi (in Q(omega), sigma_7-fixed): DOUBLED = E x E = the missing half
assert ndist(emb(I)) == 2       # i (in Q(i), sigma_5-fixed): +-i, swaps the two Z[omega] blocks
assert ndist(emb(iPi)) == 4 and iPi.norm() == p * p   # i*pi: resolved, the quartic twist (det p^2)
print("missing half = sigma_7-degeneracy of pi (E x E); the i-crossing / quartic twist lifts it")
```

> **End-note (review corrections).** Two fixes applied in place: (1) the spectrum is
> indexed by the **4 complex embeddings** `σ_k` (two conjugate pairs = 2 archimedean
> places, conjugation `σ₁₁`), not "4 places" — terminology only, the multisets are
> conjugation-closed as computed (the code's `PLACES` list is the four embeddings). (2)
> The `i`-direction recovery by `iπ` is **structural/spectral** (lifting the eigenvalue
> degeneracy, naming the abelian surface), **not operational**: the point-level `G₁↔G₂`
> crossing remains ECDLP-grade (notes 29, 32). The archimedean-vs-mod-`ℓ` contrast with
> note 51 stands with that scope attached.
