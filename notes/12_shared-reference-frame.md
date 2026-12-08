# The shared reference frame: scalars and points, each in and back

> **Verified** (toy curves). Supports `curve.py` (`scalar_frame`/`scalar_ev`,
> `point().frame()`/`Frame.xy`), `frame.py`. The correct framing of what
> [11_point-scalar-translation.md](11_point-scalar-translation.md) gestured at.

`P¹(Z[ω])` is **one shared frame**. Two things translate into it, and each has its own
**matched** lift/lower pair — same modulus up and down — so each round-trips cleanly:

| side | lift (into the frame) | lower (back) | round-trip |
|---|---|---|---|
| **scalar** `k ∈ Z/#E` | `scalar_frame(k)` — reduce mod `π−1` to `(r : 1)` | `scalar_ev` — evaluate at `λ = ω mod (π−1)` | `scalar_ev ∘ scalar_frame = id` |
| **point** `P = (x,y)` | `.frame()` — lift coords mod `π` to `(ξx : ξy)` | `.xy()` — evaluate at `β = ω mod π` | `xy ∘ frame = id` |

Both produce `Frame` objects in the **same** `P¹(Z[ω])`. Each translation is a bijection
onto its image:

- scalars `↔` their frames `{(r : 1)}`  (`#E` of them),
- points `↔` their frames `{(ξx : ξy)}`  (`#E − 1` affine, plus `O`).

The point is that it is *one* frame holding both families, reached by two faithful
round-trips — not a map from one side to the other. (The matched pairs here are exactly
what [11](11_point-scalar-translation.md)'s `Φ` was *not*: `Φ` crossed the columns, lifting
mod `π` and lowering mod `π−1`.)

## Reproducible example

```python
from draft import Curve, Frame

E = Curve.toy(79, 3); n = E.order              # gcd(pi.b, #E) = 1, so lambda exists

# scalar <-> frame : reduce mod (pi-1) up, evaluate at lambda down
assert all(E.scalar_ev(E.scalar_frame(k).vector[0]) == k for k in range(n))

# point <-> frame : lift coords mod pi up, ev at beta down
assert all(E.point(*P).frame().xy() == P for P in E.all_points())

# both land in the one shared frame P^1(Z[omega]) as Frame objects
assert isinstance(E.scalar_frame(7), Frame)
assert isinstance(E.point(*E.all_points()[0]).frame(), Frame)
print("scalar<->frame and point<->frame both round-trip in the shared P^1(Z[omega])")
```

## Scope

The scalar side needs `λ = glv_lambda()` (`ω mod (π−1)`), which exists when
`gcd(π.b, #E) = 1` — the curves we work with. The point side (`lift`/`ev`, via `β`) is
unconditional.
