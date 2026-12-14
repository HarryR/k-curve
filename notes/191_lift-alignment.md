# When do two routes force a unique lift?

[Toolkit](../draft/jet_alignment.py) · [Checks](191_code/alignment.py) ·
[Sixfold tour](190_sextic-tour.md) · [Torsion section](168_jet-lowering.md) ·
[Independent memory](183_plane-lift.md)

A signed affine point $P$ fixes its orientation already. We want its
representative on a specified lifted curve to be independent of how we
got there. Use the same model for every point and require two routes
that agree on the base to agree at the lifted point as well.

## One lap against one rotation

On the order-97 curve over $\mathbb F_{79}$, eight doublings give
$[256]P=-φP$ for every rational point. Any section compatible with
doubling and signed CM rotation must therefore satisfy

$$[256]X=(-φ)X.$$

At the first lifted level, the left side acts on the formal digit by
$256≡19\pmod{79}$, the right side by $-55≡24\pmod{79}$. The difference
is a unit. Of the 79 lifts above any signed point, exactly one satisfies
the equation. The same gap stays invertible at every higher precision
with compatible reductions. The two actions agree on the torsion
section at every level. This independently characterizes that section
using the sixfold handoff.

## General criterion

Use the split notation $X=S(P)+K(t)$ from note 168. Here $S$ is the
prime-to-$p$ torsion section, $K$ is the formal kernel, and at the
implemented levels $h=1,2$ its additive digit is modulo $m=p^h$.
Raw coordinates use modulus $p^{h+1}$. The point order is $N≠p$.

Take the integer route $[a]$ and the CM route $B=b+cω$ with
$a≡b+cλ\pmod N$. The root $λ$ is the scalar action of $φ$ on the
base group. Write $β$ for its coordinate-field root and $T(β)$ for
the compatible lifted root. Then

$$[a]X-BX=K(gt),\qquad g=a-b-cT(β)\pmod m.$$

The left side can be measured by subtraction on the lifted model
before projecting either input. It lies over infinity. Exactly
$\gcd(g,m)$ choices of $t$ make the routes agree. If $g$ is invertible,
read the digit of the discrepancy and divide by $g$. Subtracting
that kernel element from $X$ leaves the unique aligned lift.

For a general quotient lap of note 190, the first route uses the
integer representative of the multiplier raised to the lap length.
The second is the corresponding power of $-φ$. Evaluate the integer
power modulo $Nm$ by repeated squaring. This uses the known command
and the period, without enumerating the lap. Choosing another integer
representative or a different lift of a CM command can change the gap.
It is essential to specify the two actual operations.

**A universal pair of routes on this model** is $[1+N]$ and the
identity. Their gap is $N$, a unit modulo $p^h$. This is precisely
the condition $[N]X=O$. It needs the known group order and no
factorization. In contrast $[1+pN]$ and the identity leave $p$
survivors at either implemented depth. Simply increasing depth does
not make every route comparison rigid. A unit gap works starting at
the first lift. Beyond the explicit chart formulas the same uniqueness
argument uses invertibility on the successive order-$p$ kernel layers.

## Two independently chosen lifts

Set $P=(78,9)$ and $Q=(32,67)$ on $y^2=x^3+3$ over $\mathbb F_{79}$.
Use the default lifted model with coefficient $T(3)$ modulo $79^2$.
Start with the prescribed zero x-digit lifts of note 167. The rotation
comparison gives the following results.

| Input | Removed formal digit | Aligned point modulo 6241 |
|---|---:|---|
| Lift of $P$ | 60 | $(2053,3485)$ |
| Lift of $Q$ | 10 | $(3271,6071)$ |
| Second lift minus first lift | 29 | $(870,2293)$ |

The third digit is $10-60≡29\pmod{79}$. The aligned difference lowers
to $(1,2)=Q-P$ and is exactly $S(Q-P)$. In general

$$Y-X=S(Q-P)+K(t_Y-t_X).$$

The first summand is independent of both initial lift choices. Keep
the second separately if actual transported memory is relevant. If
both digits are changed by the same offset, the entire difference is
unchanged.

From the project root the comparison can be run without scalar labels
for either point.

```python
from draft import AffineJet, JetAlignment, SeededWalk, SexticTour

E = SeededWalk(3).cover.pair.curve
J = AffineJet(E,level=1)
A = JetAlignment.from_tour(J,SexticTour.for_step(E,2))
X, Y = J.lift((78,9)), J.lift((32,67))
assert A.survivors == 1
assert A.relative(X,Y) == ((870,2293),29)
assert JetAlignment.from_order(J).relative(X,Y) == A.relative(X,Y)
```

For routine canonical placement use `J.join(P)` or `J.project(X)`.
The independent route comparison tests why they work. It gives no
speed advantage over the existing projector.

## Which ambiguity is left?

* If only the sixfold reading is given, applying this rule separately
  to all six inputs still gives six oriented lifts. The rule commutes
  with rotation.
* If the signed base point is given, the aligned point on the fixed
  curve model is unique and differences are additive.
* If the missing coordinate lives in the companion's formal kernel
  of order $N^h$, multiplication by $N$ is no longer invertible there.
  Every digit at level one and the $N$ multiples of $N^{h-1}$ at level
  $h$ are killed by it. The torsion argument on the source does not
  determine a common-cover visit.
* An aligned displacement is a point. Its step count relative to a
  generator, or an index along an ordered quotient tour, is a separate
  output. A pair of endpoints alone does not specify its history.

Run `python3 -Werror -m notes.191_code.alignment`. The tests enumerate
each formal digit above the mark at both levels on the two small pairs,
compare the order and tour criteria with the projector on every small
base point on two models, and test independent offsets and reversal.
On both sides of four named k1 pairs the doubling gap is a unit. The
tests use the stored order factorizations for lap lengths and check
selected actual lifts at both levels. The order-only criterion has
no factorization dependency.
