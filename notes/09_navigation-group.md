# Navigation as the GL2(Z[omega]) group: three regimes, one power law

> **Built** (`Move` and `Navigator` in `navigation.py`; `Frame.move_to` and
> `Frame.apply` in `frame.py`).
> Unifies the `D_6` star ([04_faithful-frame-resolution.md](04_faithful-frame-resolution.md))
> with the torus unit dynamics
> ([06_torus-subfield-decomposition.md](06_torus-subfield-decomposition.md)); regimes and the
> power law from the parent project (HYPEROPS §3, §10.11).

## The picture

All field-side navigation is one group acting on `P^1(Z[omega])`: the Bianchi group
`GL_2(Z[omega])`. A *move* is such a matrix `M`. For example, `Frame.relative_to`
returns the matrix between two directions' folds. Moves sort by the **normalized trace**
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
random moves.*)* This fast-forwards `j` steps along a repeated path in
`O(log j)` matrix multiplications.

The deep point: the **torus unit `U=1+zeta` is a hyperbolic move** (`[[1,omega],[-omega,1]]`, det
`-omega`), and powering it is the Pell recurrence (`06_torus-subfield-decomposition.md`). So the
frame's tree navigation (elliptic + parabolic, `det` a 6th root of unity) and the torus's unit
dynamics (hyperbolic) are *one* `GL_2(Z[omega])` story, unified by the quadratic power law.

## What it adds (dlog-free, O(log)/polylog)

- `regime(M)` -- elliptic / parabolic / hyperbolic by `t_hat`.
- `power(M, j)` -- `O(log j)` fast-forward, with the CH trace/area readout.
- `fixed_slopes(M)` -- for hyperbolic moves, the quadratic-irrational attractor/repeller directions
  (`c z^2 + (d-a) z - b = 0`); the "where this geodesic points." The elliptic case recovers the
  finite `D_6` orbits we already have.

All field-side, no scalar: a geodesic fast-forward and a vocabulary of attractors, within the
polylog ceiling. Built on `_matmul`/`relative_to` (`topograph.py`) and the `D_6` star (`frame.py`).

## As built, and the one caveat

`navigation.py` defines `Move` (`trace`/`det`/`regime`, `__mul__`/`inverse`/`power(j)`,
`fixed_slopes()` numeric and `fixed_point_quadratic()` exact); `Frame` provides
`move_to(other)` and `apply(move)`. Verified in the demo: `power(j)` = `j`-fold composition;
the regimes on `tau`/shear/`RL`/`U=1+zeta`; `U=1+zeta` hyperbolic and powering as Pell; the
fixed-point quadratic has discriminant `tr^2-4det` (exact) and is numerically fixed at toy size.

`Frame.apply` reads the exact vector after one move. It canonicalizes the
result, so repeated moves use `Navigator` to retain their matrix state.
You can also compose at the `Move` level and apply the result once.

## Navigator: iterated navigation (moves compose)

`Frame.navigator()` creates a `Navigator` from `navigation.py`. It carries
the fold matrix and the starting lattice scale, so
`nav.apply(m).apply(m') == nav.apply(m * m')`. Its `.address()` gives the
projective word and `.node()` returns the exact `Frame`. An identity move or
a move followed by its inverse returns the original exact frame.

`move_to(other)` aligns fold matrices. When the target has a different
scale, the result follows its direction with the source scale. A general
lattice move can land outside the curve, which `Frame.xy()` detects.

```python
from draft import Curve, Move, W
from draft.eisenstein import ONE

curve = Curve.toy(79, 3)
frame = curve.point(23, 2).frame()
move = Move(ONE, W, -W, ONE)
restored = frame.navigator().apply(move).apply(move.inverse()).node()
assert restored == frame
assert restored.xy() == (23, 2)
```

## Complexity (the measured limits)

Parameters: `p` the field size; a slope's components are `O(log p)`-bit; the canonical CF word has
length `L = O(log_3 p)`. Eisenstein mul `= M(b)` for `b`-bit components.

**Field-side navigation is polylog(p)** -- within the ceiling: `address`, `fold`, `parent`/`child`,
`move_to`, one `apply` are all `O(log p * M(log p))`; `regime`/`det`/`trace`/compose/inverse are
`O(M(b))`.

**`power(j)` is `O(log j)` matrix multiplications**, but the entry *size* of `M^j` tracks the
spectral radius `rho`, so the three regimes differ in bit-cost:

| regime | `rho` | `M^j` entry bits | `power(j)` bit-cost |
|---|---|---|---|
| elliptic (the `D_6` star) | `1`, finite order | bounded | `O(log j)` (or `O(1)` mod the order) |
| parabolic (CF digits) | `1`, non-semisimple | `O(log j)` | `O(log j * M(log j))` -- polylog |
| hyperbolic (geodesics; `U=1+zeta`) | `> 1` | `O(j log rho)` | `O(M(j))` ~ `O(j^{1+eps})` |

Three facts worth stating: (i) the hyperbolic `O(j)`-bit growth is **inherent** -- the point at
geodesic distance `j` is exponentially far, so its exact coordinates are `Theta(j)` bits; (ii)
`power(j)` still beats iterating (`O(M(j))` vs `O(j M(j))`), a factor-`j` win; (iii) the growth
rate `log rho` **is the topological entropy** (`= log` Mahler measure) -- the cost of geodesic
navigation and the dynamics are the same number. The ceiling is in `p`; the geodesic distance `j`
is a separate axis.

## Exact arithmetic at full size (no floats)

The fixed slopes are a quadratic surd over `Z[omega]`: `fixed_point_surd() = (A, B, Delta)`,
`z = (-B +- sqrt(Delta))/(2A)`, `A=c`, `B=d-a`, `Delta = tr^2 - 4det`. This is exact and
size-minimal, and **fixed points are power-invariant**, so a geodesic's axis is the surd of the
*primitive* move -- never the exponentially larger powered one. Measured at **secp256k1**
(`log2 p = 256`): move entries ~252-254 bits, `Delta` ~506 bits -- all `O(log p)`. Python `float`
drops the low ~202 bits (garbage); `fixed_slopes` therefore uses **mpmath** (arbitrary precision,
sympy's backend), correct at any size (residual `2e-97` at 320-bit precision). So navigation is
exact `Z[omega]` integers + quadratic surds throughout; the only genuinely real quantities are
metric/dynamical (entropy, geodesic length), which navigation does not need.

## The shared space: point and scalar in `P^1(Z[omega])`

Both sides of the barrier live in this one tree. A point enters via its coordinate lift
`(xi x : xi y)`; a scalar enters via `Curve.scalar_frame(k)` -- the GLV-reduced short rep
`r = k mod (pi_E - 1)` as the slope `(r : 1)`. They **share the navigation**: the same `Move` acts
on both, and the CM action `glv = [omega]` is `omega`-multiplication on both (realising `x -> beta x`
on a point, `k -> lambda k` on a scalar, `lambda = glv_lambda() = omega mod (pi_E - 1)`). What is
**not** shared is the link between a point's slope and its own scalar's slope -- that map is the
discrete log. Same space, same actions, one withheld arrow.
