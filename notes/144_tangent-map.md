# From affine tangents to the nearest partner

[Checks](144_code/tangent_map.py) · [Map review](143_map-review.md) ·
[Tangent laws](101_tangent-cover.md) · [Aligned tori](115_nested-tori.md)

The nearest transfer factors into an orientation measured on the
outer curve, a correction constant on each sixfold orbit, and one
scalar multiplication on the inner curve. On the four toy pairs we
can calibrate the correction by visiting the outer grid once. The
table still grows linearly with the outer order.

## The map at one point

Use outer order $N$, outer field size $p$, marks $G,S$ and
$\rho=\pi-1$. The target is the nearest partner from [note 115](115_nested-tori.md),
independent of which historical visit occurred. Denote its scalar by
$a_G(P)$. In a calibration run with $P=[k]G$, center $k$ modulo $\rho$
and evaluate that address modulo $\pi$ to obtain $a_G(P)$.

For $P=(x,y)$ on $y^2=x^3+b$, define

$$
d(P)=-2y/x^2,\qquad t(P)=d(P)/d(G),\qquad c(P)=1-3b/y^2.
$$

Take the identity to the identity separately. On affine points $t$ is
nonzero. The six orientations have a common $c$, which determines
$y^2$ and $x^3$. Negation multiplies both $a_G$ and $t$ by $-1$.
The CM rotation multiplies both by $\beta$, since centering commutes
with unit rotations. Their quotient is therefore a well-defined
function $\Gamma_G$ of $c$ alone.

$$
\boxed{Y(P)=[t(P)\,\Gamma_G(c(P))]S,\qquad
\Gamma_G(c(P))=\frac{a_G(P)}{t(P)}\pmod p.}
$$

This is also the general form of any scalar reading with those two
orientation laws. The mark sets $\Gamma_G(c(G))=1$. It leaves the
other orbit values to be determined.

On the 97/79 pair take $G=(50,5)$ and $S=(1,43)$. A single calibrated
row serves both of these points.

| Outer point | $t$ | $c$ | $\Gamma_G(c)$ | Inner scalar | Inner point |
|---|---:|---:|---:|---:|---|
| $(32,67)$ | 25 | 75 | 16 | 5 | $(57,92)$ |
| $(25,67)$ | 22 | 75 | 16 | 36 | $(82,92)$ |

In the second row $22\cdot16\bmod79=36$. The corresponding centered
common address is $-5-5\omega$, tick 984. Its outer and inner labels
are 14 and 36. The query never uses 14. Calibration of the row used
a known example on that orbit.

## What doubling and the norm-three action supply

Let $\phi(x,y)=(\beta x,y)$ and $T=1-\phi$. Form two ratios on the
outer point. The normalization of $h$ uses $1-\beta$.

$$
m=\frac{d(2P)}{d(P)}=\frac{2(4-3c^2)}{(3c-2)^2},\qquad
h=\frac{3d(TP)}{(1-\beta)d(P)}=\frac{(3c-2)(c+2)}{(2-c)^2}.
$$

These are the two transport laws of [note 101](101_tangent-cover.md).
Clearing each denominator gives a quadratic in $c$. Eliminating the
quadratic term yields an exact inverse

$$
\boxed{c=\frac{16(2hm+2h+3m)}{24(hm+h+3m+1)}.}
$$

The denominator simplifies to $384/(3c-2)^2$. The hypotheses exclude
characteristics 2 and 3, and the nonzero images of doubling and $T$
have nonzero abscissas. Thus these ratios recover the sixfold orbit
without a root choice. When the affine coordinates are already available,
the direct formula for $c$ is cheaper.

The doubling ratio alone folds distinct orbits. For instance $G$ and
$[7]G$ have $m=76$ and require corrections 1 and 71. Their $h$ readings
are 10 and 66. Even allowing an arbitrary function $F$ of $m$, the rule
$a_G=t^e F(m)$ would require $e=1\bmod6$ by orientation. The ratio of
the two corrections would then be a sixth power. In fact
$71^{13}=-1\bmod79$. On the 1447/1483 pair, $[2]G$ and $[47]G$ share
$m=217$ and their correction ratio 172 also fails the sixth-power test.

## Can fixed powers replace the calibration?

Normalize each of the three tangent readings at its own reference,

$$
u_1=t(P),\quad u_2=d(2P)/d(2G),\quad u_3=d(TP)/d(TG).
$$

Any product of fixed integer powers of these readings, including
inverses, gives a square when all three inputs are squares. A constant
prefactor must be 1 since the three readings at $G$ are 1.

| $N$ / $p$ | $k$ | $(u_1,u_2,u_3)$, all squares | Required $a_G$, a nonsquare |
|---|---:|---|---:|
| 97 / 79 | 13 | $(5,18,55)$ | 12 |
| 1447 / 1483 | 3 | $(1293,454,727)$ | 3 |
| 673 / 661 | 27 | $(492,620,116)$ | 391 |

These witnesses exclude that entire multiplicative form on the stated
marked pairs. Formulas using sums, branching or other measurements
fall outside this test.

## A degree bound directly on the missing correction

For translation by $G$, a centered address moves by $+1$ until the
right edge of its row in the source hexagon. Write the address as
$i+j\omega$. For any fixed $j$ the allowed integers $i$ are consecutive
by convexity. If there are $B$ occupied rows then exactly $N-B$ edges
satisfy $a_G(P+G)=a_G(P)+1$. Each remaining edge has a nonzero unit
carry by [note 112](112_paired-domains.md). The circumradius bound gives
$|j|\le 2\sqrt N/3$, hence $B\le 2\lfloor 2\sqrt N/3\rfloor+1$.

Suppose a single rational expression for $\Gamma_G(c)$ has numerator
and denominator degrees at most $D$ and works on every affine point.
Then $f=t\,\Gamma_G(c)$ has pole degree at most $4+6D$ on the curve.
Indeed $d$ has two double poles above $x=0$, and $c$ has three double
poles above $y=0$. Translation preserves pole degree. The function
$f(P+G)-f(P)-1$ cannot vanish identically, since summing around the
cycle would imply $N=0$ in $\mathbb F_p$. Its zeros away from the two
edges touching the identity therefore give

$$
N-B-2\le 2(4+6D),\qquad D\ge (N-B-10)/12.
$$

The necessary expanded degree grows linearly. This still permits
short arithmetic circuits with large degree, such as repeated squaring.

## Reproduce

Run `python3 -Werror -m notes.144_code.tangent_map`. The first two
ambiguity columns count distinct nonidentity observation keys that
correspond to more than one required target scalar. The third counts
doubling ratios requiring multiple corrections.

| $N$ / $p$ | Ambiguous $t$ | Ambiguous $(t(P),t(2P))$ | Ambiguous $m$ | Calibrated rows | Exact outputs | $N-B$ |
|---|---:|---:|---:|---:|---:|---:|
| 97 / 79 | 30 | 0 | 3 | 16 | 97 | 84 |
| 1447 / 1483 | 414 | 0 | 17 | 241 | 1447 | 1396 |
| 673 / 661 | 204 | 0 | 10 | 112 | 673 | 640 |
| 43 / 31 | 12 | 6 | 1 | 7 | 43 | 34 |

The last example matters. Two normalized tangent readings both equal
$(20,6)$ at $[2]G$ and $[5]G$, yet their target scalars are 2 and 4.
The norm-three ratio separates the two orbits.

The checks calibrate from labeled samples and compare every output
with geometric projection. The query uses only the marks, the affine
input and the calibrated table. The run disables outer scalar
multiplication, scalar evaluation, point enumeration and direct label
transfer during queries. The table has $(N-1)/6$ entries. A query
takes constant field work plus one inner scalar multiplication.
The outstanding cost is computing $\Gamma_G(c)$ without global setup.
