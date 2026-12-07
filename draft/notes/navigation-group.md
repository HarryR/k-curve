# Navigation as the GL2(Z[omega]) group: three regimes, one power law (design sketch)

> **Design sketch (core verified in prototype); build scope TBD.** Would extend
> `topograph.py` / `frame.py`. Unifies the `D_6` star
> ([faithful-frame-resolution.md](faithful-frame-resolution.md)) with the torus unit
> dynamics ([torus-subfield-decomposition.md](torus-subfield-decomposition.md)); regimes
> and the power law from the parent project (HYPEROPS §3, §10.11).

## The picture

All field-side navigation is one group acting on `P^1(Z[omega])`: the Bianchi group
`GL_2(Z[omega])`. A *move* is such a matrix `M` (e.g. `AffineTopograph.relative_to`, which
already returns the transform between two nodes' folds). Moves sort by the **normalized trace**
`t_hat = tr(M)^2 / det(M)` (with `det` a unit, so `t_hat = tr^2 * conj(det) in Z[omega]`):

| regime | test | draft meaning |
|---|---|---|
| **elliptic** (finite order) | `t_hat in {0,1,2,3}` (rational) | the `D_6` star: `tau` (ord 6), `K` (ord 4), `sigma`, `neg`, `glv` -- the `mu_6`/`mu_4` cells around the hole |
| **parabolic** | `t_hat = 4` | the CF digits `L`, `R` -- `parent`/`child`, content/scaling |
| **hyperbolic / loxodromic** | otherwise | geodesics; the torus unit `U=1+zeta` (det `-omega`); attractors are quadratic irrationals (`RRL -> 1+sqrt3`) |

*(Verified:* `tau,K` elliptic; `L` parabolic; `RL`, `U=1+zeta` hyperbolic.*)*

## The one law that unifies them: Cayley-Hamilton

Every move satisfies `M^2 = tr(M) M - det(M) I`, so

```
M^j = F_j M - det(M) F_{j-1} I ,   F_0=0, F_1=1, F_{k+1} = tr*F_k - det*F_{k-1}.
```

Hence `power(j)` is `O(log j)` (repeated squaring; the 2-term `F`-form gives the trace/signed-area
of the result cheaply -- HYPEROPS §9.4/§10.11). *(Verified:* CH form `==` repeated squaring on 500
random moves.*)* This is the capability the draft lacks: a **fast-forward** of `j` steps along a
repeated path (a geodesic / periodic word) in `O(log j)` rather than folding a length-`j` word.

The deep point: the **torus unit `U=1+zeta` is a hyperbolic move** (`[[1,omega],[-omega,1]]`, det
`-omega`), and powering it is the Pell recurrence (`torus-subfield-decomposition.md`). So the
frame's tree navigation (elliptic + parabolic, `det` a 6th root of unity) and the torus's unit
dynamics (hyperbolic) are *one* `GL_2(Z[omega])` story, unified by the quadratic power law.

## What it would add (dlog-free, O(log)/polylog)

- `regime(M)` -- elliptic / parabolic / hyperbolic by `t_hat`.
- `power(M, j)` -- `O(log j)` fast-forward, with the CH trace/area readout.
- `fixed_slopes(M)` -- for hyperbolic moves, the quadratic-irrational attractor/repeller directions
  (`c z^2 + (d-a) z - b = 0`); the "where this geodesic points." The elliptic case recovers the
  finite `D_6` orbits we already have.

All field-side, no scalar: a geodesic fast-forward and a vocabulary of attractors, within the
polylog ceiling. Already present to build on: `_matmul`/`_matinv` and `relative_to`
(`topograph.py`), and the `D_6` star (`frame.py`).

## Build options (to decide)

1. **Full `Move` object** -- wraps a `GL_2(Z[omega])` matrix: `trace`/`det`/`regime`,
   `compose`/`inverse`, `power(j)`, `fixed_slopes()`; `AffineTopograph`/`Frame` gain
   `.move_to(other)` and `.apply(move)`. Unifies the `D_6` star, the CF digits, and the torus unit
   as one type.
2. **Minimal** -- add `O(log j)` word/move powering (the fast-forward) + `regime` classification to
   the existing nodes; no separate type, no `fixed_slopes`.

Recommendation: the full `Move` object -- it is the structure that actually unifies frame and
torus, and `relative_to` already hands us the matrix; the cost is one small class plus two
accessors. But the minimal version delivers the one missing capability (hyperbolic fast-forward)
if we want to stay lean.
