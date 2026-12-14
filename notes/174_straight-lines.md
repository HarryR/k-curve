# Straight lines, calibration and the first bend

[Toolkit](../draft/jet_line.py) · [Experiment](174_code/lines.py) ·
[Lowering](168_jet-lowering.md) · [Product](169_jet-product.md) ·
[Higher jets](170_affine-multipliers.md)

We use two notions of straightness. A **synchronized line** is a
translated graph of an additive identification between the two formal
digits and the opposite point groups at level one. An **equally spaced
walk** has a constant difference between successive observations. The
second test uses the order and sampling interval. Neither test refers
to a Euclidean chord in a drawing of a torus.

## Calibration from retained lifts

Split the outer jet into $(P,a)$ and the inner into $(R,k)$. Write
$x=(k,a)$, $Y=(P,R)$ and $N=E(\mathbb F_p)\times F(\mathbb F_q)$.
At level $h$ the labels live modulo $q^h,p^h$. A bar reduces each
to its first digit. Our line model is
$$
\boxed{Y=B+\bar x G,\qquad
\bar xG=([k]G_E,[a]G_F).}
$$
Both marks must be nonzero. At level one the graph projects bijectively
to both label and point pairs. At level two it is the full preimage of
the first-level graph, so membership alone imposes no constraint on
the extra digits. Any additive map from those higher labels to $N$
factors through their reductions because the target components have
prime order and there are no cross-prime homomorphisms.

For a component of order $m$, take two observations with distinct
label residues $x_i,x_j$. Then
$$
G=[(x_j-x_i)^{-1}](Y_j-Y_i),\qquad B=Y_i-[x_i]G.
$$
The inverse is in the scalar field. The output is a point. Any
additional sample must give zero residual $Y-B-[x]G$. The two sides
can use different pairs of witnesses. Equal residues with unequal
points are inconsistent, as are unequal residues with equal points.
Constant residues with constant points leave the mark undetermined
if the intercept is free. For a line known to pass through the origin,
include the zero state as an observation.

Two nondegenerate samples **fit** the line. A third can test a
prediction. Reversing the sample order negates both differences,
so the fitted line stays fixed. Negating just the label axis changes
the mark sign. For evenly spaced samples, the oriented step is the
difference of the two label pairs in their full precision. The period
of a step $(u,v)$ is
$$
\operatorname{lcm}\left(q^h/\gcd(q^h,u),p^h/\gcd(p^h,v)\right).
$$
Elapsed whole periods are invisible to modular endpoints. A straight
interpolation on a continuous torus would require selecting integer
representatives of the two increments.

## What selects the line?

At first order there are $(q-1)(p-1)$ choices of full mark. Every
line through zero is stable under the paired CM commands, which scale
a digit and its opposite point by the same multiplier. This symmetry
does not identify an absolute calibration.

Fix the ordinary marked multiplication of note 169, with marks $G_0$.
In residual coordinates the line reads $U=B+\bar x(G-G_0)$.
Closure under multiplication forces $B=0$ because squaring $(0,B)$
gives $(0,0)$. Then squaring $(1,G-G_0)$ doubles its residual while
keeping the label one. This forces $G=G_0$, which also suffices.
Thus there is exactly one product-closed graph of this form. The
choice of product has already fixed the marks. Rebuilding the product
with another mark changes the selected graph.

The experiment checks all 72 and 7488 full marks of the two toy pairs.
All pass the CM test with $H$. Exactly one per pair passes product
closure. The unmarked square-zero product has no such full graph.

## Exact starting positions for a repeated command

For a marked address sequence $z_{i+1}=Az_i+b$, take the two
components separately. Write $a,b,x$ for their local residues and
$n=m^h$. The increments satisfy $v_{i+1}=a v_i$ and
$v_0=(a-1)x+b$. Consequently **all** steps are equal exactly when
the first second difference vanishes:
$$
\boxed{(a-1)^2x=-(a-1)b\pmod n.}
$$
This also follows for all subsequent samples by multiplying the
second difference by $a$. It assumes a repeated fixed command.
Three arbitrary observations cannot certify an unspecified future walk.

Put $g=\gcd((a-1)^2,n)$. If $g$ does not divide the right side,
there are no starts. Otherwise divide by $g$ and invert the reduced
coefficient to obtain one class modulo $n/g$. The toolkit returns
the two classes in outer, inner order. A modulus of one allows every
start. Stationary walks count as equally spaced. To require actual
motion, exclude starts with both first increments zero.

| Update on 97/79 | Level one | Level two |
|---|---|---|
| $z+H$ | All | All |
| $Hz$ | Zero only | Zero only |
| $Hz+1$ | Fixed point (82,46) | Fixed point (5708,599) |
| $\pi z+1$ | Inner label 1, outer arbitrary | None |
| $(1+L)z$ | All, stationary | All, possibly moving |
| $(1+L)z+1$ | All | None |

Here $H=6+3\omega$ and $L=\pi(\pi-1)$. In the last row, at
level one $L=0$, so the step is one. At level two $L^2=0$ but
$L\ne0$, and the second difference is $L^2z+L=L$ at every start.
The two motions remain on the same marked graph. Equal spacing is
lost one level above the identical affine projection.

For an exact nonzero initial second difference $c$ in the local
prime-adic scalar ring the first visible failure is at level
$1+v_m(c)$. This is a criterion for a **specified** command and
start. The explicit coordinate charts currently support levels 1 and 2.

## Reproducible walk

```python
from draft import Eis, JetCover, JetLine, SeededWalk, affine_step, straight_starts

C = SeededWalk(3).cover
J = JetCover(C)
H = Eis(6, 3)
path = [J.from_address(Eis(1)+i*(H-1)) for i in range(3)]
line = JetLine.fit(J, path[:2])
assert line.marks == C.marks
assert line.residual(path[2]) == (None, None)
assert line.step(path) == (13, 12)
assert line.step(path[::-1]) == (84, 67)
assert affine_step(C.pair, map(J.lower, path)) == ((76, 23), (34, 86))
assert straight_starts(J, 1+C.period, Eis(1)) == ((0, 1), (0, 1))
assert straight_starts(JetCover(C, level=2), 1+C.period, Eis(1)) is None
```

| Sample | Crossed labels | Outer point | Inner point |
|---|---|---|---|
| 0 | (1,1) | (50,5) | (1,43) |
| 1 | (14,13) | (25,67) | (27,26) |
| 2 | (27,25) | (24,70) | (58,27) |

The alternative third sample $H^2$ has labels $(2,11)$. It lies on
the fitted graph but fails equal spacing. Changing just the high
tangent digit of one second-level sample can likewise preserve the
whole first-level observation and change the step test.

## Cost and the affine boundary

For $s$ supplied paired jets, fitting and checking use $O(s\log(pq))$
group operations at fixed depth and constant working storage in
points. The starting-position test uses two linear congruences and
local command evaluations, polynomial in bit length. Neither requires
enumeration. The exhaustive controls in
`python3 -Werror -m notes.174_code.lines` are separate. They include
all 91 and 8281 address starts on 13/7 at the respective levels for
six updates.

With affine observations alone, `affine_step` tests equality of
successive point differences in linear time in the sample count.
It returns the oriented **point step**. Every possible full mark gives
a bijection from first-order labels to the same point set. Changing
the marks and inversely rescaling the unobserved labels preserves all
the affine observations. Even with marks specified, extracting a
numerical step from an arbitrary point difference still requires
the corresponding scalar identification. Canonical torsion lifting
supplies zero tangent digits, so it cannot recreate discarded labels.
