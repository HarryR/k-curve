# What survives the telescoping chord product?

[Toolkit](../draft/chord_transport.py) · [Checks](179_code/product.py) ·
[Chord response](178_chord-response.md) · [Controlled starts](177_controlled-starts.md)

On the 97-point curve over $\mathbb F_{79}$, 48 doublings close the
point orbit. The chord derivative ratios multiply to 1. A tangent
carried along the same walk returns multiplied by 38. These are two
different measurements, and only the second distinguishes this loop
from standing still.

## A product valid through the reflection centre

Fix a finite anchor $Q$. At an ordinary point use slope as the local
coordinate and write $S(P)=D(P)=x_P-x_{P+Q}$ for its derivative in
invariant units. Choose the following exceptions once for the entire walk.

* At $-Q$ use reciprocal slope with derivative 1.
* At infinity use reciprocal slope with derivative $-1$, since
  $(x-x_Q)/(y-y_Q)$ starts with $-z$ for $z=-x/y$.
* At $P=-Q/2$ use $D$ itself as the coordinate. Its derivative
  $S(P)=4y_P$ follows from note 178 and is nonzero on these odd
  prime-order groups. This requires the oriented branch. It cannot
  reconstruct orientation from an unoriented slope measurement alone.

The literal slope ratio is undefined at a zero. These chart changes
give a well-defined derivative between local coordinates instead.
For example, from $47Q$ via $48Q$ to $49Q$ on the 97-point curve the
slope derivatives are $22,0,57$. The selected scales are $22,45,57$.
The two translation factors are $20,75$ modulo 79. Their product is
$78=-1$, exactly the exchange of branches. The intermediate scale
cancels regardless of its nonzero normalization.

Let $P_{i+1}=F_i(P_i)$ and let $a_i$ be the derivative of $F_i$ in
invariant tangent units. By the chain rule the measured coordinate
derivative of the composite is

$$
\prod_{i=0}^{n-1}\left(a_i\frac{S(P_{i+1})}{S(P_i)}\right)
=\frac{S(P_n)}{S(P_0)}\prod_{i=0}^{n-1}a_i.
$$

With no transported perturbation, the bare ratios give only the first
factor. On a closed loop it is 1. Translation contributes $a_i=1$,
doubling contributes 2, and CM by $u+vω$ contributes $u+vβ$ modulo
the field prime. This uses a fixed anchor and fixed translation
offsets when differentiating. Moving both inputs together changes the
derivative. A zero multiplier kills the tangent.

## Compressing a known walk

For repeated $F(P)=[α]P+B$, let $r$ be the evaluation of $α$ modulo
the point order and $a$ its evaluation in the coordinate field. Then

$$P_n=[r^n]P_0+[1+r+\cdots+r^{n-1}]B,\qquad
J_n=a^n S(P_n)/S(P_0).$$

`chord_power` uses modular powering and the geometric sum (equal to
$n$ when $r=1$) on these prime-order groups. After evaluating the
command it costs $O(\log(n+1))$ modular multiplications plus a bounded
number of inversions and two scalar multiplications on the curve.
`chord_transport` accepts endpoints and a supplied differential product.
An arbitrary list of distinct commands still needs to be read.

## Paired loop counter

Use the same positive doubling command on both curves. On the outer
side 2 has order 48 modulo 97 and order 39 modulo 79. Hence one
48-step point loop acts on the tangent by $2^{48}=38\pmod{79}$ of
order 13. In the second formal digit ring the multiplier is
$4067\pmod{79^2}$ of order $13\cdot79=1027$.

The companion exchanges the primes. Both point orbits and both
first-order tangent actions close after $\operatorname{lcm}(48,39)=624$
steps. Work in each curve's own formal kernel, ordered by field prime.
At level two the paired multipliers for one such block are

$$2^{624}≡1+73·79\pmod{79^2},\qquad
  2^{624}≡1+31·97\pmod{97^2}.$$

Suppose we retain an initial unit digit $t_0$ and its transported
digit $t_1$ after $k$ whole blocks. On the side with field prime $p$
and coefficient $c$, take $R=t_1/t_0\bmod p^2$. Binomial expansion
gives $R=1+kcp\bmod p^2$. Therefore

$$ k≡\frac{R-1}{p}c^{-1}\pmod p.$$

The division by $p$ is exact integer division on the reduced
representative. CRT returns $k\bmod7663$ from the two measurements.
For example $k=1234$ gives residues 49 and 70. Counts separated by
7663 blocks are indistinguishable at this depth.

This readout costs a few modular operations given the block and
retained units. In general the block must close the point and first
tangent actions, and $c$ must be nonzero modulo its prime. A zero
coefficient requires a deeper measurement. A torsion lift with zero
initial digit stays at zero. Lifting an affine endpoint afresh discards
the history, so the count is unavailable from that endpoint alone.

Run `python3 -Werror -m notes.179_code.product`. The checks compare
directly perturbed lifted chord coordinates with the chain rule on
both small pairs and sampled walks on both sides of four k1 pairs.
The paired count test uses actual level-two jets on the 97/79 example
and known powers reduced by the lifted group exponent to generate
test observations. It includes zero, single-side wraps and a full wrap.
