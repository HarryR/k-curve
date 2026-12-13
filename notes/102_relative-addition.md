# Addition from two projected points and their relative orientation

Run [the example](102_code/relative.py) with `python3 -m notes.102_code.relative --example`.
Omit `--example` to run the exhaustive controls. We use the prime-order,
split $j=0$ fixtures and $(c,d)$ coordinates of [note 101](101_tangent-cover.md).
Let $N\ge7$ be the group order and $p$ the field characteristic, $p\nmid N$.

## What needs to be known?

For two affine points $P,Q$ the three inputs are

$$
c_P,\quad c_Q,\quad \rho=\frac{d_Q}{d_P}.
$$

Write $B(c)=1728(1-c)/(c+2)^4$. The relation $bd^6=B(c)$ gives
$\rho^6=B(c_Q)/B(c_P)$. For known attainable projections this specifies
six possible ratios. They differ by sixth roots of unity. The ratio itself
need not be a root of unity. If both points are given, compute it directly.
If only the two projections are supplied, the choice generally matters.

A common rotation or reflection multiplies both orientations by the
same unit, leaving $\rho$ unchanged. The 36 choices of two lifts fall
into six sets of six, classified by this ratio. The output retains the
projection of the sum and its orientation **relative to the first input**.
Recovering an absolute point also requires the original orientation.

## The common frame

Use the change of coordinates $(x,y)\mapsto(d_P^2x,d_P^3y)$ on both
points. On the resulting model $E_{B(c_P)}$, express an input $(c,e)$
with $e=d/d_P$ as

$$
X=\frac{12}{(c+2)e^2},\qquad Y=-\frac{eX^2}{2}.
$$

Thus the two inputs in this frame are $(c_P,1)$ and $(c_Q,\rho)$.
Their affine coordinates are $(X_1,Y_1)$ and $(X_2,Y_2)$. For a secant,

$$
m_* = \frac{Y_2-Y_1}{X_2-X_1},\qquad
X_3=m_*^2-X_1-X_2,\qquad Y_3=m_*(X_1-X_3)-Y_1.
$$

For doubling at relative orientation $e$ use $m_*=-3/e$. For a
vertical chord return $O=(1,0)$ and slope reading zero, following
[note 97](97_chord-telescoping.md). For an affine result $R=P+Q$,

$$
\boxed{c_R=3X_3^3/Y_3^2-2,\qquad M=d_R/d_P=-2Y_3/X_3^2.}
$$

The code uses homogeneous coordinates until the final division, then
shares one inverse across $c_R,M,m_*$. The identity is a separate
tag. Addition in an already chosen frame accepts it on either side.
`relative` checks the ratio equation for supplied attainable affine
fibers. The rationality test for an untrusted $c$ is in note 101.

### Worked example

On $y^2=x^3+3$ over $\mathbb F_{79}$ take $P=4Q=(39,25)$ and $Q=(25,67)$.
Then $(c_P,d_P)=(70,37)$, $(c_Q,d_Q)=(75,53)$ and $\rho=42$.
The shared curve is $y^2=x^3+35$, with inputs $(66,34)$ and $(18,69)$.
Their chord has slope 47 and their sum is $(71,47)$ **on that model**.
This gives $(c_R,M)=(36,1)$, hence $(c_R,d_R)=(36,37)$ and
$R=(24,9)=5Q$ on the original curve.

| $\rho$ | 18 | 19 | 37 | 42 | 60 | 61 |
|---|---:|---:|---:|---:|---:|---:|
| $c(P+Q)$ | 49 | 67 | 78 | 36 | 25 | 60 |

## Successive steps and slope transport

For a third input $T$, define $\rho_{A,B}=d_B/d_A$. If $R=P+Q$ is
affine, the next relative orientation is

$$
\rho_{R,T}=\rho_{P,T}/M,\qquad
\rho_{P,T}=\rho_{P,Q}\rho_{Q,T}.
$$

Successive output multipliers telescope to the final orientation
divided by the initial one. If an intermediate sum is $O$, the ratio
with it as denominator is undefined. Keep the existing frame through
that step. The next nonidentity point can again serve as an anchor.

For $h(c)=dZ(P)$ the [slope addition law](97_chord-telescoping.md) gives

$$
h(c_R)=M\left(h(c_P)+\rho^{-1}h(c_Q)+m_*\right).
$$

This follows because slopes and $Z$ both scale by $d_P$ in the shared
model. To sum slopes efficiently, keep that single frame and use

$$
(A,u)\oplus(B,v)=(A+B,u+v+m_*(A,B)).
$$

Associativity follows from the slope cocycle. Starting with $(P,0)$
and adding $(Q,0)$ successively gives exactly the outgoing slope sum.
Thus binary computation of $(P,0)\oplus[L](Q,0)$ returns

$$
R=P+[L]Q,\qquad
S_* = d_P\sum_{i=0}^{L-1}m(P+iQ,Q)
=d_P\left(Z(R)-Z(P)-LZ(Q)\right).
$$

There is no $Z$ evaluation in the binary algorithm. The last expression
provides an independent test. The normalized result uses the initial
frame throughout. To recover the original sum divide by $d_P$ once.

| $L$ from $4Q$ | Endpoint | $(c_R,d_R/d_P)$ | $S_*$ | Original sum |
|---:|---|---|---:|---:|
| 1 | $5Q$ | $(36,1)$ | 47 | 76 |
| 2 | $6Q$ | $(31,12)$ | 60 | 55 |
| 3 | $7Q$ | $(67,45)$ | 4 | 30 |
| 93 | $O$ | $(1,0)$ | 19 | 24 |
| 94 | $Q$ | $(75,42)$ | 19 | 24 |
| 97 | $4Q$ | $(70,1)$ | 48 | 44 |
| 100 | $7Q$ | $(67,45)$ | 52 | 74 |

Three and 100 steps end at the same point. Their sums differ by
$-NZ(Q)=44$ in the original field. The supplied length carries that
information. Two endpoints alone cannot distinguish the two histories.

## Exactly when do orientations collide after addition?

Denote the six units by $\mu_6$ and the projected orbit of a point by
$[P]_{\mu_6}$. Fix $Q$ and vary its orientation by $v\in\mu_6$.
A repeated projected sum means
$P+vQ=u(P+wQ)$ for some $v\ne w$ and some unit $u$. Necessarily $u\ne1$.
Putting $z=v/(uw)$ gives

$$
P=uw\,\frac{1-z}{1-u}Q,\qquad z\ne1,\quad uz\ne1.
$$

Here fractions are endomorphism ratios on the rational group. All
nonzero differences $1-u$ are associates of $1,2$ or $\tau=1-\phi$.
They are invertible on this group since their norms are 1, 4 or 3.
Consequently only the following seven projected inputs can collide:

$$
Q,\quad 2Q,\quad Q/2,\quad \tau Q,\quad Q/\tau,\quad
2Q/\tau,\quad \tau Q/2.
$$

Conversely each distinct-type ratio occurs because $uz=1$ would give
equal norms for $1-z$ and $1-u$. For the unit ratio choose
$z=u=-\phi$, so $uz\ne1$. Thus the list is exact up to coincidences
among the seven projections themselves. For a fixed $Q$, all other
projected inputs have six different projected outputs. This uses the
order-six unit action generated by CM and point negation.

On the marked curve, among 256 ordered affine projection pairs, 144
give six different projected sums, 64 give five, and 48 give four.
Each input still has a unique answer once the ratio is supplied.

## Polylogarithmic targets and actual costs

Let $\ell=\lceil\log_2 p\rceil$ and let $s$ be the bit length of a
positive supplied $L$. The model counts field additions, multiplications
and inversions separately. It assumes curve parameters and valid inputs.
A field operation is not a constant number of bit operations.

| Task | Cost | Information required |
|---|---|---|
| One relative sum and normalized slope | Fixed field arithmetic, at most one inversion | Two admissible projections and $\rho$ |
| Validate a projection by a sixth-power test | $O(\log p)$ field operations | Model and projection |
| Evaluate the slope primitive $Z$ | $O(\log N)$ group and field operations | Point and known group order, $p\nmid N$ |
| Endpoint and accumulated chord slope for $L$ repeats | $s-1+\operatorname{popcount}(L)$ merges | Start and step in a shared frame, supplied $L$ |
| Arbitrary independently supplied steps | $O(L)$ merges, including input processing | Ordered list of steps |
| General prefix sums of $x$, $c$, $d$, or six lifted area components | Direct replay costs $O(L)$, a calibrated fixed cycle costs $O(N)$ to build | No uniform polylogarithmic evaluator established |

For positive $L$, the leading bit initializes the block. Each later
bit doubles it, each later one bit adds the unit block, and the final
merge adds the start. For $L=0$ the function returns the start and zero.
The state is a constant number of field elements, plus the bits of the
input length. The example implementation scans a binary string.

| Supplied $L$ | Bits | Ones | Merges |
|---|---:|---:|---:|
| $10^6$ | 20 | 7 | 26 |
| $2^{64}-1$ | 64 | 64 | 127 |
| $2^{256}-1$ | 256 | 256 | 511 |
| $2^{256}+1$ | 257 | 2 | 258 |

These are operation counts, not elapsed times. A merge does more field
arithmetic than ordinary affine addition. For $\ell$-bit field elements
let $M(\ell)$ denote modular multiplication cost and $I(\ell)$ inversion
cost. The binary walk costs $O(s(M(\ell)+I(\ell)))$ bit operations
with these arithmetic conventions. For example, exponentiating for an
inverse gives $I(\ell)=O(\ell M(\ell))$. This is polynomial in input
bit lengths. A table indexed by all $N$ points has exponential size in
$\log N$ even if each lookup is cheap.

The remaining research target is a short composition law for a richer
accumulated observable with no cycle-sized setup. The forward computation
above uses the supplied length. Recovering an unknown length or winding
from endpoints is a separate inverse question.

## Checks

The script checks all 237,525 ordered point pairs across the 21 note 101
models, including identity, tangent and inverse cases. It verifies the
ratio classification on all 6,494 ordered affine projection pairs.
On the marked curve it checks all 912,673 associativity triples, including
the slope coordinate, and 18,915 walks covering all starts and lengths
from 0 to 194. It compares both fixed-frame and changing-frame transport
with direct iteration. The long examples use the independent $Z$ identity.
