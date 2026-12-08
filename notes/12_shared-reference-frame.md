# The shared reference frame: scalars and points, each in and back

> **Verified** (toy curves). Supports `curve.py` (`scalar_frame`/`scalar_ev`,
> `point().frame()`/`Frame.xy`), `frame.py`. The correct framing of what
> [11_point-scalar-translation.md](11_point-scalar-translation.md) gestured at.

`P¹(Z[ω])` is the **shared space of directions**. Points and scalars each have a
**matched** lift/lower pair — same modulus up and down — so each round-trips cleanly:

| side | lift (into the frame) | lower (back) | round-trip |
|---|---|---|---|
| **scalar** `k ∈ Z/#E` | `scalar_frame(k)` — reduce mod `π−1` to the vector `(r, 1)` | Evaluate `frame.vector[0]` with `scalar_ev` at `λ = ω mod (π−1)` | `scalar_ev(scalar_frame(k).vector[0]) == k` |
| **point** `P = (x,y)` | `.frame()` — lift coords mod `π` to the vector `(ξx, ξy)` | `.xy()` — evaluate at `β = ω mod π` | `xy ∘ frame = id` |

Both translations are bijections onto their images as exact `Frame` objects.
Each frame carries a direction word and the exact lattice scale described in
[note 04](04_faithful-frame-resolution.md). The projective word by itself can
identify several points. On `Curve.toy(79, 3)`, the points `(23, 2)` and
`(31, 13)` have the same word and different scales.

The choice of lowering map depends on the source. The map `Φ` in
[note 11](11_point-scalar-translation.md) lifts modulo `π` and lowers modulo
`π−1`, so it is a different construction.

## Reproducible example

```python
from draft import Curve, Frame

E = Curve.toy(79, 3); n = E.order              # gcd(pi.b, #E) = 1, so lambda exists

# scalar <-> frame : reduce mod (pi-1) up, evaluate at lambda down
assert all(E.scalar_ev(E.scalar_frame(k).vector[0]) == k for k in range(n))

# point <-> frame : lift coords mod pi up, ev at beta down
assert all(E.point(*P).frame().xy() == P for P in E.all_points())

# both use Frame, and distinct points can share a projective direction
assert isinstance(E.scalar_frame(7), Frame)
a, b = E.point(23, 2).frame(), E.point(31, 13).frame()
assert a.word == b.word and a.s != b.s
assert a.xy() == (23, 2) and b.xy() == (31, 13)
print("scalars and points round-trip through exact frames")
```

## Scope

The scalar side needs `λ = glv_lambda()` (`ω mod (π−1)`), which exists when
`gcd(π.b, #E) = 1` — the curves we work with. The point side (`lift`/`ev`, via `β`) is
unconditional.
