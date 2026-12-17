# Does a cyclotomic abscissa filter give a smaller cover?

[Checks](212_code/filters.py) · [Cyclotomic seeds and clocks](131_ninth-cyclotomic.md) ·
[Sixfold tour](190_sextic-tour.md) · [Paired observations](199_paired-coordinates.md)

A smaller set of readings can still require the original state to
advance. For a reading $f$ and a motion $D$, the exact test is

$$f(P)=f(Q)\quad\Longrightarrow\quad f(DP)=f(DQ).$$

Equivalently, the number of distinct pairs of consecutive readings
must equal the number of distinct current readings. The motion here
is simultaneous doubling, and each coordinate uses its own field.
We keep infinity as a separate symbol on each side.

## What the two ninth-root polynomials forget

Write $u=x^3$. Then

$$\Phi_9(x)=u^2+u+1,\qquad \Phi_{18}(x)=u^2-u+1.$$

Each forgets the six CM orientations. Beyond that, the first can
identify $u$ with $-1-u$, the second $u$ with $1-u$. This follows by
factoring the difference between two readings. Keeping both readings
on the **same** curve recovers $u=(\Phi_9-\Phi_{18})/2$ exactly.
The pair therefore gives an exact representation of the sixfold
quotient. Its doubling update uses

$$D(u)=\frac{u(u-8b)^3}{64(u+b)^3}$$

from the tangent formula on $y^2=x^3+b$. The point-order assumptions
exclude $y=0$. Known scalar multiplications respect the sixfold
quotient since they commute with CM. Translation by a fixed nonzero
mark need not respect it.

A test for $\Phi_9(x)=0$ alone selects no affine points over 79 or
97. It requires an element of order nine, and neither multiplicative
group has one. This is different from keeping the field value or
using the integer polynomial to rescale a clock in note 131.

## The full cover versus the chosen walk

Use the order-97 and order-79 groups of [note 203](203_transfer-fibres.md).
The full cover has $97\cdot79=7663$ states, with
$(16+1)(13+1)=238$ states after quotienting by the six units on
each side independently. The marked doubling orbit has 624 states
and 104 after that same quotient.

| Outer, inner readings | Full cover readings | Full cover transitions | Walk readings | Walk transitions |
|---|---:|---:|---:|---:|
| $u,u$ | 238 | 238 | 104 | 104 |
| $\Phi_9,\Phi_9$ | 224 | 238 | 104 | 104 |
| $\Phi_9,\Phi_{18}$ | 208 | 238 | 96 | 104 |
| $\Phi_{18},\Phi_9$ | 224 | 238 | 104 | 104 |
| $\Phi_{18},\Phi_{18}$ | 208 | 238 | 96 | 104 |

For example, on $y^2=x^3+3$ over field 79, the points $(57,39)$
and $(70,71)$ give $u=17,61$ and the same $\Phi_9$ value 70.
After doubling their readings are **4 and 27**. Pair both with the
same companion to get a counterexample on the common cover.

Thus 224 readings do not define a 224-state doubling system. Two
consecutive readings recover all 238 quotient states in this example.
On the marked walk the outer collision crosses two different doubling
cycles, so it never occurs within the chosen cycle. A separate check
on the 96-reading walk is that 96 does not divide 104, as any period
of a deterministic quotient of this cycle must.

The check also tests $\Phi_n$ for $n=9,18,\ldots,180$. These
polynomials have only powers divisible by three. On neither full
finite component does any of them give a nonconstant doubling
quotient strictly smaller than its $u$ grid. This is a bounded search.

## Why a global polynomial in u cannot fold doubling further

Over a field of characteristic $p>3$ with $b\ne0$, let $f(u)$ be
a polynomial of degree $m>1$ with $p\nmid m$. There is no rational
function $R$ satisfying $f(D(u))=R(f(u))$ as a rational identity.

Work over the algebraic closure. The poles on the left are infinity
and $-b$, of orders $m$ and $3m$. Thus $R$ has a finite pole $v$,
and every preimage of $v$ under $f$ must be $-b$. It follows that
$f(u)=v+a(u+b)^m$ for some $a\ne0$. Writing $w=u+b$, the Laurent
series of $R(f(u))$ can have only powers divisible by $m$.

But $D(u)=(w-b)(w-9b)^3/(64w^3)$ starts with nonzero coefficients
$729b^4/64$ and $-972b^3/64$ at powers $-3,-2$. Hence $f(D(u))$
contains a nonzero term at power $-3m+1$, since $m$ is nonzero in
the field. This contradicts the required powers. In particular this
rules out the extra quadratic folds of both displayed polynomials
as universal rational doubling coordinates.

This proof allows coincidences on finite samples. It does not exclude
rational filters with denominators, filters mixing both components,
additional retained readings, or other choices of motion.

Run `python3 -Werror -m notes.212_code.filters` to reproduce the
counts, the collision and the bounded search.
