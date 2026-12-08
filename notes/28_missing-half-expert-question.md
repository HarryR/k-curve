# The torus's missing half: a question for an expert

> **Open question** (structure verified on toy curves). Supports `torus.py`
> (`Torus`, `Z12.from_omega`, `fix_structure`) and `curve.py` (`torus()`).
> Continues [19_torus-crossing-arrow.md](19_torus-crossing-arrow.md) and
> [02_torus-connections.md](02_torus-connections.md). Runnable:
> [28_code/gap.py](28_code/gap.py).

## The gap

Let `K = Q(ω)`, `ω = ζ₃`, `O_K = Z[ω]`; let `E/F_p` be an ordinary `j=0` CM curve
with Frobenius `π ∈ O_K`, so `#E(F_{p^n}) = N_{K/Q}(1 − π^n)`. Let
`L = Q(ζ₁₂) = K(i)`, the compositum `K·Q(i)`, `[L:K] = 2`, `O_L = Z[ζ₁₂]`, and let
`T = (O_L ⊗ R)/O_L` be the rank-4 torus with automorphism `U = π ∈ O_K ⊆ O_L`
(this is exactly `curve.torus()`). Then

```
Fix_T(U^n) = O_L/(1 − π^n) ≅ (O_K/(1 − π^n))²   (as O_K-modules),
#Fix = N_{L/Q}(1 − π^n) = (#E(F_{p^n}))².
```

**The structural fact.** As a free rank-1 `O_L`-module, `O_L = O_K·1 ⊕ O_K·i`.
Multiplication by `π` is `O_K`-scalar, hence **block-diagonal** on this splitting:
it drives the two `O_K`-copies identically and does nothing in the `Q(i)/μ₄`
direction (`i = ζ₁₂³`). So `Fix_T(U^n)` is the Serre tensor
`O_L ⊗_{O_K} T_π E ≅ E × E`, with the Weil pairing the perfect form coupling the
copies (the "crossing arrow" of [19](19_torus-crossing-arrow.md)).

Consequently the **point-level** map `E → T` fills only the diagonal copy; the
complementary `i`-fiber is unconstrained, so `E → T → E` is **not** an invertible
roundtrip — only `E × E ↔ T` (or `π ↦ counts`) is faithful. The rank-4 torus
receives only the *diagonal (counting) half* of a two-point object.

The snippet confirms it: `U_π` has empty odd slots `(−10, 0, 3, 0)`, mult-by-`U_π`
is block-diagonal into two identical `π`-blocks `[[−10,−3],[3,−7]]`, and
`Fix_T(π^n)` has paired invariant factors `(97,97)`, `(3,3,2037,2037)`,
`(2,2,246962,246962)` — the fingerprint of two equal copies. The moment `U`
leaves `O_K` (`i·π`, or the default `1+ζ₁₂`) the copies couple and `Fix` stops
being a square.

## The question

Of the three ways to close the gap, **which admits an invertible point-level
roundtrip whose per-operation cost stays polylog in `p`** (and in `n` via the
tower; cf. [the polylog-ceiling rule](README.md)), and which is the richest? Cost
is measured in field/lattice operations as a function of `log p`.

### Option A — pairing-coupled `E × E ↔ T`

Keep `U = π`. Accept that `T` coordinatizes **pairs**: `(P, Q) ↦ O_L/(1 − π^n)`
with `P` in the `1`-copy, `Q` in the `i`-copy, and the Weil pairing `e(P, Q)` the
explicit crossing arrow; invert via the `O_K`-CRT/Smith splitting.
- **Cost determinant:** one pairing evaluation (Miller, polylog) + a rank-2 `O_K`
  lattice lift → roundtrip **polylog**. Single-point is the diagonal special case
  (no new data, no inverse).

### Option B — descend to the rank-2 torus `C/O_K`

The minimal faithful home for a *single-point* roundtrip is
`T' = (O_K ⊗ R)/O_K`, where `Fix_{T'}(π^n) = E(F_{p^n})` **exactly**. Build
`P ↔ T'` invertibly; retain `T` only as the `(#E)²` counting shadow.
- **Cost determinant:** single rank-2 `O_K` reduction → **cheapest / polylog**,
  but abandons the `μ₄`–`μ₆` (rank-4) reconciliation: the `i`-direction is
  discarded, not explained.

### Option C — a non-scalar rank-4 automorphism

Replace `U` by `U' ∈ O_L \ O_K` with a genuine `μ₄` component (e.g. `U' = i·π` or
`U' = 1 + ζ₁₂`), so `Fix_T(U'^n) ≠ (#E)²` and the copies couple. The question
becomes: **of which arithmetic object is `U'` the Frobenius-analogue** — which
abelian surface / which Hecke Grössencharacter (cf.
[25](25_grossencharacter-explicit.md)) has this as its local factor?
- **Cost determinant:** richest (genuinely rank-4 dynamics), but the embedding of
  *geometric* points is undefined until that object is identified → roundtrip cost
  is **ill-posed** pending the identification; `U'` may correspond to no single
  curve's points.

## What we're asking

Rank A/B/C by (i) existence of an invertible point-level roundtrip, (ii)
asymptotic cost of that roundtrip in `log p`, (iii) mathematical interest.

**Our prior:** A is both invertible and polylog while still using the rank-4
structure; B is cheaper but throws the structure away; C is richest but has no
cost-defined roundtrip yet. We'd like the expert to confirm or overturn this — in
particular whether C's `U' = 1 + ζ₁₂` corresponds to an identifiable surface whose
points *do* embed, which would move it above A.

> **End-note (expert resolved — see [29](29_quarter-turn-twist-is-the-coupling.md)).**
> The prior above is **overturned**. There is *no* polylog point→lattice roundtrip
> in any of A/B/C: a forward additive encoder `points → R/δ_nR` would itself be an
> ECDLP algorithm, so the costly crossing (unlabeled geometric point → explicit
> additive lattice coordinate) is the discrete log, common to all three. Only
> `lattice → point` (given a generator) and geometric↔geometric are easy.
> Corrected ranking: **B** for a single original point; **C with `U' = iπ`** —
> a quartic twist of `E²`, Frobenius `Jπ`, `J(P,Q)=(−Q,P)`, genuinely coupled — is
> the richest arithmetic option; **A** only when the inputs are two independent
> points (the pairing is unnecessary for the splitting and cannot encode an
> arbitrary pair). `U' = 1 + ζ₁₂` is **not** a Frobenius (`N=1≠q²`, Weil).

## Reproducible example

```python
from draft import Curve
from draft.eisenstein import Eis
from draft.torus import Torus, Z12, ONE12, ZETA12

E = Curve.toy(79, 3)                                  # #E = 97
Upi = Z12.from_omega(E.pi.a, E.pi.b)                  # U = pi, as curve.torus() uses

# U = pi lies in Z[omega]: the odd (i-direction) slots are empty
assert Upi.c[1] == 0 and Upi.c[3] == 0

# mult-by-U is block-diagonal on {1,z^2} (Z[omega]) vs {z,z^3} (i-direction)
M = Upi.mul_matrix()
assert all(M[i][j] == 0 and M[j][i] == 0 for i in (0, 2) for j in (1, 3))

# Fix_T(pi^n) = (point group)^2: every invariant factor is paired, order = (#E_n)^2
T = Torus(Upi)
for n in (1, 2, 3):
    fix = T.fix_structure(n)
    ef = (Eis(1, 0) - E.pi ** n).norm()               # #E(F_p^n)
    assert all(fix.count(d) % 2 == 0 for d in set(fix))
    prod = 1
    for d in fix:
        prod *= d
    assert prod == ef * ef

# leaving Z[omega] couples the copies -> Fix is no longer a perfect square
assert Torus(ONE12 + ZETA12).fix_structure(1) == ()   # 1+zeta: unit at n=1
print("rank-4 torus holds E x E; U=pi fills only the diagonal (counting) half")
```
