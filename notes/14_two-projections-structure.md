# How the two point-projections relate: note 12 factors note 11

> **Verified** (toy `#E=97` and mid-size `#E=999007`). Supports `curve.py`
> (`scalar_ev`, `lift`) and `frame.py` (`Frame.from_xy`). The structural relation
> between [11_point-scalar-translation.md](11_point-scalar-translation.md) (the `Φ`
> labelling) and [12_shared-reference-frame.md](12_shared-reference-frame.md) (the
> structured frame), on a single curve.

Both projections of a point into the scalar field start from the **same input** --
the coordinate lift `(ξx, ξy) = (lift(x), lift(y)) ∈ Z[ω]²`:

- **note 11 (`Φ`)** evaluates each component at `λ`:
  `Φ(P) = (scalar_ev(ξx), scalar_ev(ξy)) ∈ F_ℓ²`;
- **note 12** encodes the *vector* `(ξx, ξy)` as a `Frame` `(W, s)` -- canonical
  direction word `W` (fold `p = (A, C)`) and exact content scalar `s`, with
  `(ξx, ξy) = s·p = (s·A, s·C)`.

## The factorization

`scalar_ev : a + bω ↦ a + bλ` is the **quotient map** `Z[ω] → Z[ω]/(π−1) ≅ F_ℓ`
(`λ² + λ + 1 ≡ 0`), hence a *ring* homomorphism -- additive **and** multiplicative.
Applying it to `(ξx, ξy) = (s·A, s·C)` distributes:

$$\Phi(P) = \bigl(\mathtt{scalar\_ev}(s)\cdot\mathtt{scalar\_ev}(A),\ \mathtt{scalar\_ev}(s)\cdot\mathtt{scalar\_ev}(C)\bigr).$$

So note 12's datum **factors** note 11's pair into two independent pieces in `F_ℓ`:

| piece | what it is | source |
|---|---|---|
| **content scalar** `c = scalar_ev(s) ∈ F_ℓ` | the overall `F_ℓ`-scale of `Φ(P)` | the frame's content `s` |
| **direction** `(scalar_ev(A) : scalar_ev(C)) ∈ P¹(F_ℓ)` | the projective slope, scale-free | the frame's word `W` alone |

Two consequences, both verified:

1. **The projective slope `(s_x : s_y) ∈ P¹(F_ℓ)` depends only on the note-12
   direction word** -- the content cancels: `(s_x : s_y) = (scalar_ev(A) : scalar_ev(C))`.
2. **note 11 is the `scalar_ev`-image of note 12, componentwise**, and note 12 tells
   you *exactly how* `Φ` factors: scale `c` from the content, direction from the word.
   note 12 is the finer object; note 11 is `scalar_ev ∘ (s·p)`.

(Degenerate case: `c = scalar_ev(s) = 0` exactly when `(π−1) \mid s`, giving
`Φ(P) = (0, 0)`; generic `s` -- a small gcd -- avoids it.)

## Why this is the useful decomposition

Destructuring the blind pair `(s_x, s_y)` (note 13) mixes scale and direction. The
note-12 factorization hands them to you separately, so the destructor set applies to
each **factor**:

- the **content** `c ∈ F_ℓ^*` -- a single scalar; its multiplicative destructors
  (`characters`, `tower_digits`, order) are the scale's own structure;
- the **direction** `(A : C) ∈ P¹(F_ℓ)` -- a projective point; its `involutions` /
  `psl2_cycle` / cross-ratio destructors are the word's structure, independent of scale.

That is a strictly more structured starting point than hitting `(s_x, s_y)` blind.

## Reproducible example

```python
import sympy
from draft import Curve, Frame

E = Curve.toy(79, 3)                 # #E = 97 prime, lambda exists
assert sympy.isprime(E.order)
ell, sev = E.order, E.scalar_ev

for P in E.all_points():
    if not (P and P[0]):
        continue
    x, y = P
    sx, sy = sev(E.lift(x)), sev(E.lift(y))          # note 11: Phi(P)
    fr = Frame.from_xy(E, P)                          # note 12: the frame (W, s)
    A, C = fr.slope                                   # direction p = fold(W)
    v0, v1 = fr.vector
    assert (v0, v1) == (E.lift(x), E.lift(y))         # same input vector

    c = sev(fr.s)                                     # content scalar in F_ell
    assert (c * sev(A) % ell, c * sev(C) % ell) == (sx, sy)   # Phi = content * direction

    if sy and sev(C):                                 # slope is content-free
        assert sx * pow(sy, -1, ell) % ell == sev(A) * pow(sev(C), -1, ell) % ell

print("note 12 factors note 11: Phi = scalar_ev(content) * direction, slope content-free")
```

## Scope

`ℓ = #E` prime, `λ = glv_lambda` exists (`gcd(π.b, #E) = 1`). The factorization is
exact and holds pointwise; it is a statement about the two *projections*, independent
of any scalar `k` (both maps are dlog-free functions of the point's coordinates).
Next: run the note-13 destructors on each factor (`content`, `direction`) on a single
budgeted curve, rather than on the blind pair.
