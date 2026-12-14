# Can one projective coordinate carry reversible translation?

[Three laws](200_three-laws.md) · [Linear states](140_global-winding.md) ·
[Checks](201_code/translation.py)

Take a point $G$ of prime order $q$ and let $P$ range over its cyclic
group, including the identity. Suppose a nonconstant label
$L(P)\in\mathbb P^1(\mathbb F_p)$ admits two fixed rational maps over
the label field, of reduced degrees $d_+,d_-$, with

$$T_+(L(P))=L(P+G),\qquad T_-(L(P))=L(P-G).$$

There is **no assumption on how the labels were computed**. They could
come from a table, a lift, a learned rule or a high-degree function.
Only the updates have a degree budget. Each must work at every label,
including the wrap, with no extra branch or hidden register.

## A bound independent of the labelling

If $q$ does not divide $p(p-1)(p+1)$, then

$$\boxed{d_+d_-\ge q-1.}$$

1. The forward update makes the labels a periodic sequence of period
   dividing $q$. Nonconstancy and primality force period $q$. A repeated
   label would repeat the entire future, so there are $q$ distinct labels.
   In particular $q\le p+1$ is necessary even without a degree budget.
2. The composition $T_-\circ T_+$ fixes those $q$ labels. A degree $D$
   map $[X:Y]\mapsto[A:B]$ fixes the zeros of $AY-BX$. Unless it is
   the identity this homogeneous polynomial has at most $D+1$ distinct
   projective roots. Degrees multiply under composition since the
   homogeneous pairs have no common geometric zero.
3. If $q>d_+d_-+1$, the composition is the identity as a rational map.
   Both degrees are therefore one. The forward map is in
   $\mathrm{PGL}_2(\mathbb F_p)$ and its order is divisible by $q$.
   Counting ordered independent columns and dividing by the scalar
   choices gives group order $(p^2-1)(p^2-p)/(p-1)=p(p-1)(p+1)$,
   contradicting the hypothesis.

This explains why all three counts in note 200 appear together.
If negation of the point acts on labels by a Möbius involution $J$,
then $T_-=J\circ T_+\circ J$. Even a forward-only proposal with
that symmetry must have $d_+\ge\lceil\sqrt{q-1}\rceil$ under the
same divisibility hypothesis. Inversion in each chart of note 200 is
$t\mapsto-t$, but compatibility with point negation must be proved.

## The paired case

For the group of order 97 over field 79, there are only 80 projective
labels. For the group of order 79 over field 97 there are enough labels,
but 79 divides none of 96, 97, 98. At least one update has degree nine
or higher. A change of Möbius chart preserves both degrees.

Now suppose the labels lie on the paired projective line over
$\mathbb Z/(pq)$ and both updates are Möbius maps there. CRT makes
each update act separately on the two components. Under the hypothesis
above the field-$p$ component must be constant along the order-$q$
orbit. The field-$q$ component alone carries the full cycle.

In that component a Möbius map with a $q$-cycle permutes $q+1$ points,
so the one remaining point is fixed. Move it to infinity by a Möbius
change of coordinates. The resulting affine update $x\mapsto ax+b$
cannot have $a\ne1$, since then it has a second fixed point.
Consequently it is a translation with $b\ne0$. Subtract the label of
the identity and divide by $b$ to obtain the exact additive index.

This is an equivalence for an **evaluable** label and known update.
The fixed point comes from a linear or repeated-root quadratic equation.
Conversely the index itself gives such a label with update $x+1$.
Putting both primes in one ring has isolated the required scalar
coordinate. It has not constructed it from the signed point.

## How sharp is the argument?

Over field 13, take the abstract five-cycle $0,3,12,4,6$. The maps

$$T_+(x)=x^2+3,\qquad
T_-(x)=\frac{10x^2+7x+6}{3x^2+x+1}$$

move one step forward and backward respectively. Five does not divide
$13(13^2-1)$, yet $d_+d_-=4=q-1$. The composition fixes exactly the
five displayed points. Thus the strict inequality in step 3 matters.
Run `python3 -Werror -m notes.201_code.translation`.

The result concerns a single projective coordinate per field. It does
not bound general arithmetic circuit size, multiple coupled coordinates,
piecewise updates, or algorithms without a reversible rational update.
The synchronized walk in [note 199](199_paired-coordinates.md) uses
doubling and two supplied observations, so it passes a different test.
