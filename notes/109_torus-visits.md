# Which visit to the same point?

Run `python3 -Werror -m notes.109_code.visits --example` for the 13 visits
above $(50,5)$, or omit `--example` for the [checks](109_code/visits.py).
[TangentWalk](../draft/tangent_walk.py) models the two angular coordinates
from [note 107](107_tangent-walk.md). The existing `draft.Torus` concerns
a different object, the rank-four cyclotomic torus.

## What can an observer identify?

Fix the curve, the actual CM map, a starting point and an initial tangent
coefficient. We number visits from zero, using the first arrival at each
point as angular slot zero. Changing the starting mark can change that
numbering.

| Supplied observation | What the toolkit can determine |
|---|---|
| Signed point $X$ | All the visits in its fiber remain possible, assuming $X$ belongs to the walk |
| $X$ and its tangent line | The same possibilities, since the curve fixes the tangent line at $X$ |
| $X$ and a transported vector $V$ | The field coefficient $a$ identifying this lifted state |
| A known point phase and $V$ at that point | A tag relative to the first visit and an orbit membership check |
| Two integer phases measured from the same origin | The visit and angular slot modulo one joint circuit |
| Recorded step count | The lifted state and the number of completed circuits |

If two visits have the same point, every deterministic function of that
point alone agrees. This includes the centered Hurwitz lift and $c,d$.
Even the entire future sequence of point coordinates agrees when the
same deterministic map is applied. To distinguish visits the observation
must include something that changes between them.

## The two clocks

For a CM step $A+B\omega$, the multipliers are $s=A+B\lambda\bmod N$
on the points and $h=A+B\beta\bmod p$ on the tangent coefficient.
The walk is $X_n=[s^n]X_0$, $a_n=h^n a_0$. We assume a nonidentity
point on a prime-order split $j=0$ curve, with both multipliers nonzero.
The implementation defaults to $H=6+3\omega$ and $a_0=1$.

Let $M$ be the point period, $T$ the tangent period, and $g=\gcd(M,T)$.
For $a_0=0$ use $T=1$. Otherwise $M=\operatorname{ord}_N(s)$ and
$T=\operatorname{ord}_p(h)$. The number of distinct lifts over any
visited point and the joint period are

$$
L=T/g,\qquad D=ML.
$$

The value $(p-1)/6$ in [note 108](108_secp256k1-scale.md) is a result
for that choice of map and curve. This calculation uses the two motion
periods and needs no embedding degree.

## Visit versus angular slot

For a known point phase $r=n\bmod M$, write $n=r+jM\bmod D$.
Then $j$ is the chronological visit number modulo $L$. The two torus
angles in turns are $r/M$ and $t/T$ with $t=n\bmod T$. Relative to
the first visit, the second angle advances by $M/T$ each circuit.
Numbering the equally spaced positions around the cross-section gives

$$
i=j(M/g)\bmod L.
$$

Since $\gcd(M/g,L)=1$, every slot is visited exactly once per joint
circuit. For recorded phases $(r,t)$ we require $t=r\bmod g$. The
generalized Chinese remainder theorem gives

$$
i=\frac{t-r}{g}\bmod L,\qquad
j=i(M/g)^{-1}\bmod L.
$$

For one lift both indices are zero. Use integers or exact fractions for
these calculations. A floating-point screen coordinate cannot resolve a
254-bit slot index.

### Example

With $R=(50,5)$ on the order-97 curve, $M=96$, $T=39$, $g=3$, $L=13$.
Each return advances $32\bmod13=6$ slots. The inverse stride is 11.

| Steps | Point phase $r$ | Tangent phase $t$ | Visit $j$ | Slot $i$ | Coefficient $a$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | 0 | 0 | 1 |
| 96 | 0 | 18 | 1 | 6 | 10 |
| 192 | 0 | 36 | 2 | 12 | 21 |
| 288 | 0 | 15 | 3 | 5 | 52 |
| 1248 | 0 | 0 | 0 | 0 | 1 |

```python
from draft import Curve, TangentWalk

w = TangentWalk(Curve.toy(79, 3), (50, 5))
v = w.from_phases(0, 18)
assert v == w.at(96) == w.at_slot(0, 6)
assert (v.visit, v.slot, v.vector) == (1, 6, (21, 29))
assert w.coefficient(v.point, v.vector) == 10
assert w.tag(0, v.point, v.vector) == 10
```

## Measuring a vector without knowing the clock

On the affine chart $V=(\delta x,\delta y)=a(2y,3x^2)$.
The method `coefficient` checks tangency and reads $a=\delta x/(2y)$.
Its numerical value is a label in the field. In the example $a=10$
and $t=18$ are different quantities.

For a known horizontal phase $r$, the first coefficient there is
$a_*=a_0h^r$. With $a_0\ne0$, `tag` checks the point and computes

$$
z=a/a_*=(h^M)^j,\qquad z^L=1.
$$

The membership test is exact because $h^M$ has order $L$ and generates
all $L$-th roots of unity in the field. Distinct visits give distinct
tags. A zero initial coefficient permits only the zero vector and
the method returns the identity tag for that sole visit.

If the first observation itself is the reference, the ratio of two
nonzero coefficients at the same point labels their relative visit
without knowing the global origin. Reading an integer exponent from
the tag is a discrete logarithm. The CRT calculation takes measured
phase indices as inputs. It does not derive them from unmarked points
or field coefficients. No measurement of the periodic state can recover
how many whole joint circuits have elapsed.

## Cost and checks

Setup uses SymPy multiplicative orders, which can require factorization.
Known prime factors of $N-1$ and $p-1$ with multiplicity may instead be
passed as `point_factors` and `field_factors`. No fiber table is built.
After setup, `at` reduces the step count, uses modular powers and performs
one forward point multiplication. `at_slot` and `from_phases` add modular
arithmetic. Space per visit scales with the bit lengths of the parameters.

The tests check every state and inverse phase map on five toy walks,
including an initial scale of 7, a zero vector, the identity map
and a second curve with 11 lifts. They reject incompatible phases,
off-orbit vectors and mismatched points. Six forward samples on the
note 108 curve check exact indexing and tags without enumerating its
fiber.
