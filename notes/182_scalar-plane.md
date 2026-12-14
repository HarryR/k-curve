# What can independent anchors calibrate?

[Toolkit](../draft/scalar_plane.py) · [Checks](182_code/plane.py) ·
[Coordinate stabilizers](181_coordinate-stabilizers.md) · [Signature direction](180_signature-direction.md)

There are two projections to keep separate. Take the prime-order
split CM curves of note 181, with $N>3$ and $G$ a generator. In the
abstract scalar model fix a supplied direction $d$ and put $Q=[d]G$.

$$
(s,e)\longmapsto P=[s]G-[e]Q=[s-de]G
\longmapsto f(P).
$$

One position on the curve has $N$ representatives in the plane. A
coordinate such as $x^3$ then groups six finite points together. Three
well-chosen translated readings undo the second identification. All
$N$ representatives of a given point remain indistinguishable.

## Classification of affine maps

Use $t=s-de$ and $e$ as coordinates. The fibre direction in the
original plane is $(d,1)$. Write an affine map in the adapted basis as

$$
t'=a t+b e+c,\qquad e'=g t+h e+j.
$$

It descends to a well-defined motion of the curve exactly when $b=0$.
Indeed, varying $e$ at fixed $t$ must leave $t'$ unchanged. Equivalently
the linear part must send the fibre direction into its span. The visible
motion is $P↦[a]P+[c]G$. If $b≠0$, varying the representative of even one
point sweeps the entire output curve.

There are $N^3$ descending linear parts, including singular ones. Of
these $N(N-1)^2$ are invertible since $ah≠0$ is required. Every
translation is allowed. A given invertible quotient motion has
$N^2(N-1)$ invertible affine lifts, from the choices of $g,h,j$.
If the same linear part must descend for every possible $d$, it is a
scalar matrix. Three distinct invariant lines already force this,
since a third eigenline in a two-dimensional eigenbasis forces equal
eigenvalues.

## Which orientation?

For $d=3$ over $\mathbb F_{97}$, $(7,0)$ and $(10,1)$ both represent
$[7]G$. In adapted coordinates the reflections $(t,e)↦(t,-e)$ and
$(t,e)↦(-t,e)$ both have determinant $-1$. The first acts as the
identity on the curve and the second negates the point. A further
projection to $x$ hides even that negation. Here reflection means
algebraic reversal of a coordinate. The finite field has no real
ordering. Also $a$ describes a point action modulo $N$. Assigning a
geometric tangent multiplier in characteristic $p$ requires a choice
of lifted operation as in note 178.

## Counting precisely what two anchors miss

Take shifts $0,A$ for any nonzero point $A$. Use a unique symbol for
infinity. For each of $x,y,x^3$ let $H$ be its preserving unit group
of order $m=2,3,6$ respectively. Regard these units as scalars on the
order-$N$ group. Two distinct points $P,R$ with equal readings at
both shifts satisfy

$$R=uP,\qquad R+A=v(P+A),\qquad u,v∈H∖\{1\}.$$

Neither shifted input can be infinity in a collision. Necessarily
$u≠v$, and each ordered pair of distinct nonidentity units gives
exactly one ordered collision

$$P=\frac{v-1}{u-v}A,\qquad R=uP.$$

The resulting points are distinct and the units are unique because
the action on nonzero points is free. Thus two shifts leave exactly
$(m-1)(m-2)/2$ unordered pairs. This counts pairs even when more than
two points have the same reading.

| Projection | One shift | Two distinct shifts |
|---|---:|---:|
| $x$ | $(N-1)/2$ | 0 |
| $y$ | $N-1$ | 1 |
| $x^3$ | $5(N-1)/2$ | 10 |

For $x$ this also follows from the two possible signs. A false match
$R=-P$ would require $-P+A=-(P+A)$, hence $2A=O$.

## A third anchor for the sixfold cover

Add the shift $[r]A$, with $r≠0,1$. A collision survives precisely
when $R+rA=w(P+rA)$ for a third distinct nonidentity unit $w$. Thus

$$r=\frac{(v-1)(w-u)}{(u-v)(1-w)}.$$

The toolkit enumerates the 60 ordered triples in the Eisenstein ring,
rationalizing the denominator by conjugation. The resulting 15 exact
rational numbers are

$$
-3,-2,-1,-1/2,-1/3,1/4,1/3,1/2,2/3,3/4,4/3,3/2,2,3,4.
$$

Reduction modulo $N$ preserves the identity since distinct sixth
roots remain distinct and denominators are units. Some exceptional
values may coincide at small orders. For $r=5$, cross multiplication
against every reduced fraction gives a positive difference at most
19. Hence **$0,A,5A$ separate every curve point for prime $N>19$**.
Any nonzero $A$ works without knowing its scalar. The criterion costs
constant work in the number of group elements. One can identify the
branch from a supplied candidate orbit by comparison with at most six
candidates.

## Calibration boundary

| Point order | $x^3$ alone | Shifts 0,1 | Shifts 0,1,2 | Shifts 0,1,5 |
|---|---:|---:|---:|---:|
| 97 | 240 | 10 | 4 | 0 |
| 79 | 195 | 10 | 4 | 0 |

Entries count unordered colliding pairs. In the order-97 example the
three final readings partition the 9,409 plane positions into 97
classes of 97. Any number of functions of $P$ and fixed public anchors
has the same limitation, since replacing $(s,e)$ by $(s+dλ,e+λ)$
changes none of their inputs. This holds even for anchors chosen from
earlier readings. An independent plane measurement must vary along
that line. For a linear reading $us+ve$ the criterion is $ud+v≠0$.
Obtaining such an extra reading requires additional data. The argument
does not give a complexity lower bound for identifying a point's scalar.

Run `python3 -Werror -m notes.182_code.plane`. The checks exhaust the
linear parts at order 7 with a fixed translation, enumerate actual
point readings on both small pairs, and compare all exceptional ratios
using the scalar CM actions on both sides of the four named k1 pairs.
The large-curve checks use the finite unit set, without walking the
groups or using signatures.
