# The F₁₃ isogeny volcano — the first between-curves experiment

> **Verified (static + arithmetic part); expert-specified** (`E_0: y²=x³+1` over `F_13`).
> Opens **direction B** (oriented isogeny / ring-class-group action): everything inside a
> fixed CM curve is dlog-opaque (notes 28–43), so the live structure is *between* curves.
> Promotes Frobenius-line primitives to [extension.py](../draft/extension.py). Runnable:
> [44_code/f13_volcano.py](44_code/f13_volcano.py).

## Why between curves, and two corrections carried in

Inside a fixed CM curve the `Z[ω]` torsion structure is dlog-opaque; the useful artifacts
were compression (XTR) and orientation/encoding (Moore, frames). Two premises the expert
corrected before we moved on:

- **The volcano order is not note 22's order.** Note
  [22](22_frame-obstruction-is-conductor-not-class-group.md) studied `R⊗_Z R`, a rank-4
  order in the *split algebra* `K×K` (zero divisors, trivial Picard). The volcano uses
  `O_f = Z + fO_K`, a rank-2 order in the *field* `K=Q(ω)`, whose invertible ideal classes
  can act nontrivially. The shared lesson — the conductor controls which operations survive
  a change of order — is what carries over; the orders themselves are different.
- **The closed single-curve claim is narrower than "dlog-free = `O_K`-linear."** What was
  actually verified: endomorphisms of the ordinary CM curve preserve the two Frobenius
  lines, and none of the tested readouts extracts a hidden scalar. The Moore determinant is
  itself a dlog-free *nonlinear* readout — so the correct statement is about eigenline
  preservation and non-extraction, not linearity.

## The toy and its predicted volcano

`E_0: y²=x³+1` over `F_13` has `#E=12` (trace 2), `j=0`. CM orientation `π=3+4ω`,
`N(π)=13`, and `Z[π]=Z+4O_K`, giving the conductor tower

```
Z[π] = O₄  <  O₂  <  O_K        discriminants −48, −12, −3;  class numbers 2, 1, 1.
```

Two descending degree-2 steps are available. The vertices and edges (verified; class
numbers recomputed by counting primitive reduced forms):

| step | prediction over `F_13` |
|---|---|
| start | `j(E_0)=0`, order `O_K` |
| `/⟨(−1,0)⟩` | `y²=x³+6x²−3x`, `j=11`, order `O₂` |
| descend again | kernels `(2,0),(5,0)` → `j=4`, `j=6`, order `O₄` |
| horizontal at `O₄` | a prime above `7` exchanges `j=4` and `j=6` |

`E_0` has **full rational 2-torsion** (`{4,10,12}`, since `4∣#E`), and `[ω]` (`β=3`) cycles
the three nonzero points `12→10→4→12`. The descending edges are computed by the elementary
degree-2 quotient `y²=x³+Ax²+Bx ↦ Y²=X³−2AX²+(A²−4B)X` (after translating the kernel to the
origin), which reproduces the expert's models and `j`-invariants exactly.

## The horizontal 7-edge is an orientation test (arithmetic verified)

At conductor 4 (disc `−48`), `7` splits in `O_K` and is coprime to the conductor. The
principal form `x²+12y²` does **not** represent `7`, while the nonprincipal `3x²+4y²` does
(`3+4=7`) — so a norm-7 prime ideal is the **nontrivial** class of the order-2 class group.
Both conjugate prime ideals reach the *same* other `j`-vertex through *different* kernels,
so **code that records only the destination `j` cannot distinguish the two edges** — a
clean orientation test. The two kernels are labelled by the Frobenius eigenvalues mod 7,
which are `4` and `5` (roots of `X²−2X+13`), computed with the newly-promoted
`ExtensionCurve.frobenius_eigenvalues`.

## The frame/navigation connection: transport through the kernel

A unimodular CF move changes a *basis* of a fixed `R`-module; an isogeny changes the
*lattice* by finite index — so a CF word alone specifies no volcano path (the earlier
analogy was false in that direction). The sharp, correct link: for `φ:E→E/H`, an
endomorphism `a` descends to the quotient iff `aH⊆H`. On the first descending edge
(`H=⟨(−1,0)⟩`):

- `[ω]` cycles the three 2-torsion points, so `[ω]H=⟨(10,0)⟩≠H` — it maps to a *different*
  quotient, not an endomorphism of the chosen one;
- `[2ω]` kills the kernel (`[2ω](−1,0)=[2](10,0)=O`), so it **descends** — this is the
  conductor change `O_K→O₂` expressed directly in operations the frame already knows.

By contrast, on a horizontal 7-edge at conductor 4 the chosen prime-ideal kernel is stable
under `O₄`, so the order's action transports. **That contrast — a map that moves the kernel
vs. one that stabilizes it — is what the next build measures**, relating navigation to
isogenies without pretending a CF digit is an isogeny.

## Core promotion (this note)

Per the expert's steer, `extension.py` gains the dlog-free Frobenius-eigenline tooling that
notes 39–43 kept re-implementing. For prime `ell ≠ p`,
`frobenius_eigenvalues` solves the quadratic with a square root of
`t²−4p` modulo `ell` and requires two distinct roots. `eigenvalue_of`
labels a nonzero point on one line. `eigen_component` projects a torsion
point to one line via `[(r₁−r₂)⁻¹](Frob(P)−[r₂]P)`. `eigen_components`
returns both projections in eigenvalue order. The runnable script tests
the split and recombination on all 49 points of `E[7]`.

## Deferred — the next build

The actual horizontal **7-isogeny**: take the two 7-eigenline kernels (Vélu), confirm both
quotients have `j=4↔6` exchanged, and
check that both conjugate ideals reach the same vertex through the *different* kernels
(labelled `4`/`5` mod 7). Then the transport measurement: whether the XTR coordinate, its
orientation, or the CM action carries across an edge whose kernel we control — the positive
control (horizontal, `O₄`-stable kernel) vs the negative (descending, `[ω]`-moved kernel).

On the starting curve `E₀`, the eigenvalues `4,5` have orders 3 and 6.
Both lines are therefore rational over `F_{13⁶}`. The order of `13 mod 7`
is 2 and gives the field degree for the 7th roots of unity.

## Reproducible example

```python
from draft import Curve
from draft.eisenstein import Eis
from draft.extension import ExtensionCurve
P = 13

def jinv(a2, a4, a6):
    b2, b4, b6 = (4*a2) % P, (2*a4) % P, (4*a6) % P; b8 = (4*a2*a6 - a4*a4) % P
    c4 = (b2*b2 - 24*b4) % P
    disc = (-b2*b2*b8 - 8*b4**3 - 27*b6*b6 + 9*b2*b4*b6) % P
    return (c4**3 * pow(disc, -1, P)) % P
def two_isogeny(a2, a4, a6, x0):                         # quotient by <(x0,0)>, degree 2
    A = (3*x0 + a2) % P; B = (3*x0*x0 + 2*a2*x0 + a4) % P
    return (-2*A) % P, (A*A - 4*B) % P, 0

E0 = Curve.toy(13, 1); pi = Eis(3, 4)
assert E0.order == 12 and pi.norm() == 13 and 2*pi.a - pi.b == 2     # trace 2, Z[pi]=Z+4O_K
assert jinv(0, 0, 1) == 0
a2, a4, a6 = two_isogeny(0, 0, 1, 12); assert (a2, a4, a6) == (6, 10, 0) and jinv(a2, a4, a6) == 11
assert jinv(*two_isogeny(6, 10, 0, 2)) == 4 and jinv(*two_isogeny(6, 10, 0, 5)) == 6
assert not any(x*x+12*y*y == 7 for x in range(3) for y in range(2))   # principal form misses 7
assert ExtensionCurve(E0, 2).frobenius_eigenvalues(7) == (4, 5) or \
       set(ExtensionCurve(E0, 2).frobenius_eigenvalues(7)) == {4, 5}
print("F_13 volcano: j = 0 -> 11 -> {4,6}; 7-edge is the nontrivial class (eigenvalues 4,5)")
```
