# An oriented chord frame and the walk through a fixed point

[Note 83](83_following-the-chord.md) found parallel chords whose endpoint
profiles and relative alignment agree. Here we fix an actual point
$Q=(a,b)$. This fixes the line offset once its slope is known. One more
choice remains even on the same line. Which of the two other intersections
is the moving point?

[ChordFrame](../draft/chord_frame.py) keeps the marked endpoints and
provides all three intersections, the line, its relative parameter and
the displacement representations. [ChordState](../draft/chord_frame.py)
uses a slope and one branch bit with a known affine anchor. The two
implementations advance independently.

## Replay

```python
from draft import ChordFrame, Curve
from draft.cell import J, TAU

E = Curve.toy(79, 3)
Q = (25, 67)
start = ChordFrame(E, (22, 12), Q)
state = start.state()
for f in start.walk(97):
    assert state.resolve(E, Q) == f
    assert f.apply(TAU).apply(J).P == E.add(f.P, Q)
    state = state.advance(E, Q)
assert f == start
```

Run the [trace exporter](84_code/walk.py) from the repository root.
It writes 195 records, starting with the initial frame and including
both intermediate and completed steps.

```sh
python3 -m notes.84_code.walk > chord-walk.csv
python3 -c 'from draft.demo import exercise_chord_frame; exercise_chord_frame()'
```

Each CSV row uses its own ordered endpoints. On the intermediate
$\tau$ rows the local second endpoint generally differs from the fixed
anchor. The $J$ rows restore it. The quaternion coordinates are doubled.
The Eisenstein CF word and scale describe the canonical lift of the
displacement, with the tangent vector used on doubling. The Gaussian
word and scale describe the same vector via its cyclotomic representation.
A chord involving infinity has no affine displacement, so those columns
are empty. The line, endpoints and third intersection remain available.

## A signed pair for the star

Use $V=(P,-Q)^t$ with $R=-P-Q$ in the elliptic curve group. Matrix entries
now act on points by the group law and CM. For the generators from
[Note 81](81_hurwitz-cell-actions.md), decoding the signed pair gives

| Action | New ordered triple |
|---|---|
| $-\tau$ | $(Q,R,P)$ |
| $-\sigma_1$ | $(Q,P,R)$ |
| $-I$ | $(-P,-Q,-R)$ |
| $J=R_i$ | $(Q,-P,P-Q)$ |
| $J\tau$ | $(P+Q,Q,-P-2Q)$ |

Thus the star permutes the intersections and reflects the line. Its
twelve states can coincide in the presence of stabilizers. For three
distinct finite intersections on a nonvertical line,
$\lambda=(x_R-x_P)/(x_Q-x_P)$ normalizes the endpoints to 0 and 1.
Cycling gives $1/(1-\lambda)$ and swapping gives $1-\lambda$.
The other values follow by composition. Reflection fixes this parameter.
The implementation also allows 0 or 1 when the third point repeats
an endpoint. It returns None if the normalization is undefined.

A step on the signed pair is the shear
$J\tau=\left(\begin{smallmatrix}1&-1\\0&1\end{smallmatrix}\right)$.
It uses group addition internally. The quaternion attached to each
new frame is measured from its new displacement. Applying the same
shear directly to the old displacement answers a different question.

## The coordinate plane

For a line $Ax+By+C=0$ and a coordinate transformation
$M=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$, the
dual action gives coefficients proportional to
$(dA-cB,aB-bA,\det(M)C)$. The implementation evaluates an Eisenstein
matrix in the base field and normalizes to $B=-1$ for finite slopes,
$A=1$ for vertical lines and $C=1$ for the line at infinity.

On the example, the initial chord is $y=71x+30$. Transporting its
coordinates by $(x,y)\mapsto(x-y,y)$ gives $y=43x+56$ on the transported
cubic. Acting on the signed point pair gives $y=5x+21$ on the original
curve. The demo checks incidence in the appropriate plane for each.

## Advancing without the point pair

Write $x=a+d$ on the line $y=b+md$ and subtract the curve equation at
$Q$. Factoring out the known intersection $d=0$ leaves

$$
d^2+(3a-m^2)d+3a^2-2bm=0.
$$

Its roots are $d_P=x_P-a$ and $d_R=x_R-a$, counted with multiplicity.
Order their residues in $[0,p)$. Bit zero selects the smaller and bit one
the larger. Use zero for a repeated root. A finite slope with a nonsquare
discriminant has no rational moving endpoint.

To advance, select the *other* root $d_R$. The new moving point is
$-R=(a+d_R,-b-md_R)$. Hence

$$
\boxed{d_{P'}=d_R,\qquad m'=-m-2b/d_R.}
$$

The other root on the new line is $m'^2-3a-d_R$. Compare its residue
to $d_R$ to get the next bit. The implementation takes a modular square
root to recover the old roots. Keeping $d_P$ explicitly instead would
give $d_R=m^2-3a-d_P$ by Vieta. The compact state is lossless given $Q$,
and carries enough information to recover the point. No speedup is assumed.

When $d_R=0$, the new moving point is $-Q$. For a vertical line encode
$-Q$ by bit zero and infinity by bit one. These advance as
$-Q\to O\to Q$. At $Q$ use the tangent slope $3a^2/(2b)$, or the
vertical branch zero if $b=0$. The full frame also allows $Q=O$ and
then the walk is stationary. The compact encoding requires affine $Q$.

## Why keep the bit?

The initial line through $(25,67)$ has two residual points.
Both choices have slope 71, offset 30 and the same unordered intersections.

| Bit | Moving point | Third intersection | Next moving point | Next slope |
|---|---|---|---|---|
| 0 | (17,52) | (22,12) | (22,67) | 0 |
| 1 | (22,12) | (17,52) | (17,27) | 5 |

The example disproves deterministic slope-only transport. One bit
suffices uniformly with a fixed affine anchor. Across the 97 moving
points, 48 lines occur twice and one occurs once. Steps 60, 61 and 62
traverse $-Q$, infinity and $Q$. The walk returns to the initial frame
at step 97.
