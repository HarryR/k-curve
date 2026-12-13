# Centering a chord at a half-anchor

[Note 85](85_branch-and-reversal.md) identifies the exchange of residual
intersections with negation after translation. Here is the explicit
coordinate change and its inverse, implemented in
[ChordChart](../draft/chord_chart.py).

## The field map

On $E:y^2=x^3+B$ fix an affine anchor $Q=(a,b)=2H$, $H=(h,k)$.
Write $U=P+H=(X,Y)$ and $t=3h^2/(2k)$ for the tangent slope at $H$.
Since $Q$ is finite, $k\ne0$. The line through $P,Q$ has slope

$$
\boxed{m=-t-\frac{2k}{X-h}},\qquad
\boxed{X=h-\frac{2k}{m+t}}.
$$

In particular $X=h$ corresponds to the vertical line and $X=\infty$
to $m=-t$. The matrix on the homogeneous column $[X:1]$ is
$\left(\begin{smallmatrix}-t&th-2k\\1&-h\end{smallmatrix}\right)$
of determinant $2k$. Both directions act on the whole projective line.

To derive the formulas, write the residual intersections as
$P=U-H$ and $R=-U-H$. Put $l_\pm=(Y\pm k)/(X-h)$.
The group law gives
$$
x_P=l_+^2-X-h,\quad x_R=l_-^2-X-h,\qquad
y_P=-Y+l_+(X-x_P),\quad y_R=Y-l_-(X-x_R).
$$
Subtracting yields
$$
z=x_P-x_R=\frac{4kY}{(X-h)^2},\qquad
y_P-y_R=z\left(-\frac{3h^2}{2k}-\frac{2k}{X-h}\right),
$$
using $Y^2-k^2=X^3-h^3$. This proves the slope identity generically,
hence as a rational map, including the tangent values by continuation.
At $U=O$, $P=R=-H$, giving the tangent of slope $-t$ directly.

## Recovering orientation

For a finite slope the residual quadratic from
[Note 84](84_oriented-chord-frame.md) gives the ordered roots
$d_P,d_R$. The stored bit compares their residues in $[0,p)$.
Their field difference is $z=d_P-d_R$, so the two signs of the
discriminant root correspond to the two signs of $Y$ via
$Y=z(X-h)^2/(4k)$. Conversely $d_P=(m^2-3a+z)/2$.
At the vertical line the two centered points are $-H$ and $H$ in
branch order. At centered infinity there is one branch.

For $p=79$, $B=3$, $Q=(25,67)$ we get $H=(36,72)$ and $t=27$.
Thus $m=52+14/(X-36)$. The two traversals of slope 71 illustrate
all four orientation conventions.

| Previous slope | Current slope | Branch | $P$ | $z$ mod 79 | $U$ | Next slope |
|---:|---:|---:|---|---:|---|---:|
| 0 | 71 | 1 | (22,12) | 5 | (70,8) | 5 |
| 5 | 71 | 0 | (17,52) | 74 | (70,71) | 0 |

Both give the same x-only topograph node. The bit labels do not imply
a global choice of parity of $Y$.

## Differential addition and the two-slope walk

Let $X_-=x(U-Q)$ and $X_+=x(U+Q)$. Adding and subtracting the ordinary
abscissa formulas gives
$$
X_+ = \frac{2(aX(X+a)+2B)}{(X-a)^2}-X_-,
\qquad
Y=\frac{(X_- - X_+)(X-a)^2}{4b}.
$$

The first equation advances two consecutive slopes by mapping both to
abscissae, performing differential addition and mapping back. The second
recovers the oriented centered point **without a square root** for
$b\ne0$. Reversing traversal swaps the neighboring abscissae.
At $X=\infty$ both neighbors have abscissa $a$. At $X=a$, one neighbor
is infinity and the other has abscissa $x(2Q)$. For $b=0$, both are
infinity in that case and the two-slope orientation decoder is unavailable.
These formulas assume a consistent pair of consecutive observations.

```python
from draft import ChordChart, ChordState, Curve

E = Curve.toy(79, 3)
chart = ChordChart.at(E, (25, 67))
assert chart.to_x(71) == 70 and chart.to_slope(70) == 71
assert chart.topograph(71).x() == 70
assert chart.centered(ChordState(71, 1)) == (70, 8)
assert chart.from_slopes(0, 71) == (70, 8)
assert chart.from_slopes(5, 71) == (70, 71)
assert chart.next_slope(0, 71) == 5
```

## Which choices exist over the base field?

At odd group order $N$, the unique half is $[(N+1)/2]Q$. At even
order the duplication formula gives the quartic
$h^4-4ah^3-8Bh-4aB=0$. The constructor checks both ordinates above
each rational root against $2H=Q$. It chooses the lexicographically
least half, or raises if none exists. Supply a particular choice with
`ChordChart(E, Q, H)`. The original slope walk still works without a
rational half.

## Lifting the matrix to the Hurwitz lattice

`chart.lattice_action()` acts on a Hurwitz vector whose Eisenstein
limbs reduce to $[X:1]$ or $[1:0]$. After applying the action, reduce
the limbs modulo the field prime and take their ratio to get $m$.
This is a projective lift, distinct from acting on the signed point pair
or on the affine chord displacement.

An invertible Eisenstein matrix must have a unit determinant. Modulo
the field prime the six units have the square classes of $\pm1$,
since all cube roots of unity are squares. Projective scaling changes
the determinant by a square. Hence a lift exists only if
$2k=\epsilon s^2$ with $\epsilon=\pm1$. This is sufficient. Translate
by $-h$, apply the three shears
$$
\begin{pmatrix}1&s\\0&1\end{pmatrix}
\begin{pmatrix}1&0\\-1/s&1\end{pmatrix}
\begin{pmatrix}1&s\\0&1\end{pmatrix}
=\begin{pmatrix}0&s\\-1/s&0\end{pmatrix},
$$
multiply the first coordinate by $\epsilon$, then translate by $-t$.
Lift each shear entry independently. The result has determinant
$\epsilon$ exactly and realizes the required map after reduction.
By [Note 81](81_hurwitz-cell-actions.md) this belongs to the group
generated by the Eisenstein-linear cell symmetries and frame star.

For $p=97,B=3,H=(0,10)$, neither $20$ nor $-20$ is square.
The field map exists and the lattice method returns None.

## Reproduce

Run `python3 -m notes.86_code.chart` for [the exhaustive checks](86_code/chart.py).
They cover all 10,854 triples $(P,Q,H)$ with $2H=Q\ne O$ on six toy
curves, all projective inputs for their maps, rejection of anchors with
no rational half, and six marked points on secp256k1. Run
`python3 -c 'from draft.demo import exercise_chord_chart; exercise_chord_chart()'`
for the 97-step comparison against the signed pair walk.
