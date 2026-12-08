# Translating points into the scalar field (full coordinates)

> **Verified** (toy curves). Supports `curve.py` (`glv_lambda`, `scalar_frame`,
> `scalar_ev`). Continues [09_navigation-group.md](09_navigation-group.md).

## Scope

Curves with `gcd(π.b, #E) = 1`, so the scalar-side evaluation
$$\lambda=\mathtt{glv\_lambda}()=\omega \bmod (\pi-1)\in\mathbb Z/\#E,\qquad \lambda^2+\lambda+1\equiv 0$$
exists (it needs `π.b` invertible mod `#E`). These are the cyclic prime-order toys;
the non-cyclic ones (e.g. `Z/6 x Z/6`) have `π.b` sharing a factor with `#E` and are
out of scope here.

## The map

`scalar_ev` lowers a `Z[omega]` representative to a scalar, the scalar-side dual of `ev`:
$$\mathtt{scalar\_ev}(a+b\omega)=a+b\lambda \bmod \#E,\qquad \mathtt{ev}(a+b\omega)=a+b\beta \bmod p,\quad \beta=\omega\bmod\pi.$$
Translate a point by lowering **both** coordinate lifts:
$$\Phi:\ E(\mathbb F_p)\setminus\{O\}\ \longrightarrow\ (\mathbb Z/\#E)^2,\qquad
P=(x,y)\ \longmapsto\ \bigl(\mathtt{scalar\_ev}(\xi x),\ \mathtt{scalar\_ev}(\xi y)\bigr),$$
`ξx = lift(x)`, `ξy = lift(y)`.

## What Φ is (verified on p = 7, 13, 79, prime order)

- **Injective.** Distinct images = number of affine points; every fibre has size 1.
- **Bijective onto its image.** The `#E − 1` affine points correspond to `#E − 1`
  distinct pairs in `(Z/#E)^2` — a faithful coordinatisation of the point set.
- **Negation-equivariant.** `−P ↦ (s_x, −s_y)` (since `ξy ↦ −ξy`).
- **Not surjective** onto `(Z/#E)^2`: the image is `#E − 1` of the `#E^2` pairs.
- **Image is not on the curve mod `#E`.** `y^2 = x^3 + b` holds mod `p` (evaluated at
  `β`); `scalar_ev` evaluates at `λ`, so the relation does not transport — `Φ` is an
  injective embedding of the point set, not the curve over `Z/#E`.

The `x`-coordinate alone gives a **2-to-1** map (it folds `±P`, which share `x`); the
second coordinate restores injectivity.

| curve | `#E` | affine pts | distinct images | injective |
|---|---|---|---|---|
| `p=7,  b=4` | 3  | 2  | 2  | yes |
| `p=13, b=2` | 19 | 18 | 18 | yes |
| `p=79, b=3` | 97 | 96 | 96 | yes |

## Reproducible example

```python
from draft import Curve

E = Curve.toy(79, 3)                 # prime order #E = 97, gcd(pi.b, #E) = 1
n = E.order
lam = E.glv_lambda()                 # omega mod (pi-1);  lam^2 + lam + 1 = 0 mod n
assert (lam*lam + lam + 1) % n == 0

def translate(P):                    # point -> scalar pair in (Z/#E)^2
    return (E.scalar_ev(E.lift(P[0])), E.scalar_ev(E.lift(P[1])))

pts = E.all_points()                 # affine points (excludes O)
img = [translate(P) for P in pts]
assert len(set(img)) == len(pts)                                 # injective
assert all(translate((x, (-y) % E.p)) == (sx, (-sy) % n)         # -P -> (s_x, -s_y)
           for (x, y), (sx, sy) in zip(pts, img))
# round-trip of the scalar column:  scalar_ev o scalar_frame = id
from draft.eisenstein import Eis
assert all(E.scalar_ev(Eis(*E.glv_reduce(k))) == k for k in (1, 7, 42, n-1))
print(f"#E={n}  points={len(pts)}  distinct images={len(set(img))}  (injective)")
```

## The lift / lower square it completes

| | up (lift) | down (lower) |
|---|---|---|
| field | `lift`: `x ↦ x mod π` | `ev`: `a+bω ↦ a+bβ mod p` |
| scalar | `scalar_frame`: `k ↦ k mod (π−1)` | `scalar_ev`: `a+bω ↦ a+bλ mod #E` |

`β = ω mod π`, `λ = ω mod (π−1)` — the two evaluations of `ω`. Both columns round-trip
(`ev∘lift = id`, `scalar_ev∘scalar_frame = id`), and lift→act→lower reproduces each
side's arithmetic.

## End-note: what `Φ` actually is

`Φ` is **not** a translation through the shared reference frame, and it is not the
point's scalar/position. It composes two *different-modulus* halves: the **field** lift
`lift(x)` (the minimal-norm representative mod `π`) followed by the **scalar** evaluation
`scalar_ev` (at `λ`, i.e. mod `π−1`). So it reads a field-side representative on the
scalar side — `lift` and `scalar_ev` are the opposite columns of the square above, not a
matched pair.

What it *is*: a well-defined, deterministic, **injective labelling** of the points by
pairs in `(Z/#E)²` — well-defined because `lift` picks the canonical minimal-norm
representative, so the stated injectivity / negation-equivariance / non-surjectivity all
hold as computed. It is a reliable mapping in its own right; it is simply not the
shared-frame round-trips (`scalar_frame`/`scalar_ev` for a scalar, `.frame()`/`.xy()` for
a point) — those are in [12_shared-reference-frame.md](12_shared-reference-frame.md).
