# Following the chord from two independent point profiles

[Note 82](82_oriented-metrics.md) measured the direction of a chord
already formed. Here we start one step earlier with the two independent
profiles of its endpoints. The curve equation recovers the missing common
scale from relative alignment whenever $x_P^3\ne x_Q^3$. On the exceptional
set even the joint Hermitian Gram matrix can lose the location of the line.

## What one point profile knows

For an affine point on $y^2=x^3+B$, form the profile of its canonical
lift $(u,v)=(\xi(x),\xi(y))$. For $x\ne0$ the profile determines

$$
t=\operatorname{ev}(\bar u v)/N(u)=y/x\pmod p.
$$

The point lies on the line through the origin with slope $t$. Its possible
abscissae are the roots of $X^3-t^2 X^2+B$. For $x=0$ solve $Y^2=B$.
Recompute each candidate's profile to retain exactly those with the
original four readings. This bounds the fiber size by three without
scanning the curve. An index in sorted fiber order therefore suffices to
resolve each point individually. A three-way choice occurs at $y=0$ on
the toy curve with $(p,B)=(7,1)$.

## What relative alignment buys

Normalize a point to $(1,t)$ using $x$ as pivot, or $(0,1)$ using $y$
if $x=0$. The ratio $r$ of the second pivot to the first is **extra
information**. Write the normalized vectors as $(a,b)$ and $(c,d)$,
absorbing $r$ into the second. Thus $P=s(a,b)$ and $Q=s(c,d)$.

* For distinct points the chord direction is $(c-a,d-b)$ up to scale.
  If $c=a$ the line is vertical. Otherwise $m=(d-b)/(c-a)$.
* Subtract the two curve equations and cancel $s^2$. This gives
  $s(a^3-c^3)=b^2-d^2$. When the coefficient is nonzero we can recover
  both points, the canonical chord profile and the sum. The implementation
  checks both profiles after solving.
* If the coefficient vanishes, consistent inputs have $x_P^3=x_Q^3$ and
  $y_P^2=y_Q^2$. The points are on one sextic CM orbit, including possible
  stabilizers. Intersect the first ray with the curve and test each scale.
  Doubling uses the tangent direction $(2y,3x^2)$, which can depend on
  that scale even when the ratio is one.

The ratio can also be read from an aligned Eisenstein product of the
canonical pivot lifts $u_P,u_Q$ as
$\operatorname{ev}(\bar u_P u_Q)/N(u_P)$. The independent Gram matrices
alone omit the cross term. One can enumerate the compatible ratios and
specify an index among them instead of storing a field element.

## Parallel chords with identical joint Gram data

On $y^2=x^3+3$ over $\mathbb F_{79}$, the two rows share the same
ordered endpoint profiles, $r=55$, chord readings $(7,13,11,19)$ and
slope 71. Both have $Q=-\phi(P)$.

| $P$ | $Q$ | Line | Third intersection | Reflected sum | Then add $(34,26)$ |
|---|---|---|---|---|---|
| (22,12) | (25,67) | $y=71x+30$ | (17,52) | (17,27) | (66,27) |
| (47,40) | (57,39) | $y=71x+21$ | (39,25) | (39,54) | (50,74) |

All four lifted coordinates of the second row equal those of the first
multiplied by $1+w$. Its norm is one, so **every** entry $\bar z_i z_j$
of the joint Gram matrix agrees. The sum profiles differ, with first
two readings $(17,41)$ and $(29,15)$. Consequently no function of this
joint Gram matrix alone returns the sum profile in general.

The line offset $y_P-mx_P$ changes under the common rotation. It picks
the row in this example. A line alone need not tell us which two of its
three intersections were the inputs. Keep the resolved endpoints when
taking $x_3=m^2-x_P-x_Q$ and $y_3=mx_3+\text{offset}$. Then reflect to
$(x_3,-y_3)$ and carry this exact point as the anchor for the next chord.
A vertical line gives infinity, so the next addition returns the new
point directly.

## Reproduce

```python
from draft import Chord, Curve, StarProfile

E = Curve.toy(79, 3)
f = StarProfile.point(E, (22, 12))
g = StarProfile.point(E, (25, 67))
h = StarProfile.point(E, (34, 26))
assert f.points(E) == ((22, 12), (47, 40))
assert len(Chord.candidates(E, f, g)) == 4
for line in Chord.candidates(E, f, g, ratio=55):
    following, = line.follow(h)
    print(line.offset, line.third, line.sum_point, following.sum_point)
```

Run `python3 -c 'from draft.demo import exercise_chord; exercise_chord()'`.
The test enumerates the affine pairs on both toy curves, compares all
candidate sets to the fibers, and checks the reflected sums against
`Curve.add`. At $p=79$ there are 96 affine points and 90 profiles.
Each row below counts distinct observed input records, grouped by the
number of distinct **points** they can sum to.

| Input record | 1 sum | 2 sums | 3 sums | 4 sums |
|---|---:|---:|---:|---:|
| Two profiles | 7,056 | 1,008 | 12 | 24 |
| Two profiles and pivot ratio | 9,150 | 30 | 0 | 0 |

The rows have different denominators because one pair of profiles may
admit multiple ratios. These counts describe this toy curve only.
