# When does a factor change the additive sum?

[Point rectangle](207_point-rectangle.md) · [Sum reflection](208_sum-projection.md) ·
[Exhaustive checks](209_code/factors.py) · [AUTOS](../AUTOS.md)

For the rectangle with $c=14,d=15$ and $j^2=7$, the largest subgroup
of the two norm-one rotations on which the paired sum is injective has
**560 elements**. The full group has 7840 elements. The explanation is
which divisors admit the reflection from note 208.

## Additive span and cancellation

Take a nonzero column $z=c+dj$ at point order $r$. Via a mark this
denotes the point pair $([c]G,[d]G)$. Multiplication is in the quadratic
scalar field with $j^2=\delta$ nonsquare. The additive span is over
$\mathbb F_r$.

* Every subgroup of the split scalars leaves the column in the line
  spanned by $z$.
* A norm-one subgroup of order $m>2$ spans the entire plane from
  **every** nonzero start. It contains a non-scalar $u$ because its
  intersection with the scalars is contained in $\{1,-1\}$. The
  vectors $z,uz$ are independent since $z$ is invertible.
* The sum of an orbit under either local subgroup of order $m>1$ is
  zero. Multiplying the sum by any nonidentity group element permutes
  its summands. The only fixed vector of that multiplication is zero.
  This vector sum over all visits differs from adding two entries
  at one visit, which is the observation below.

These factors govern additive symmetries. Each individual curve group
still has prime order. For example the order-seven rotations at order
97 do not produce a point of additive order seven.

## How many sums distinguish a restricted orbit?

Write $S(z)=c+d$ and $T(z)=c+\delta d$. On the norm-one orbit of
$z$ the only possible second input with the same sum is

$$
J(z)=-\frac{1-j}{1+j}\bar z,
\qquad (S,T)\longmapsto(S,-T).
$$

Indeed the norm fixes $T^2-\delta S^2$ and the two linear coordinates
determine $z$. Define $h=J(z)/z$, a norm-one element, and let
$e=\operatorname{ord}(h)$. For the unique subgroup $H_m$ of order
$m\mid r+1$, conjugation acts by inversion, so

$$
J(uz)=h u^{-1}z,\qquad u\in H_m.
$$

If $e\nmid m$, the entire reflected orbit misses $H_m z$. All $m$
sums are distinct. If $e\mid m$, reflection pairs elements *inside*
the orbit and its fixed points solve $u^2=h$. With $g=\gcd(2,m)$ the
squaring map has kernel size $g$ and image size $m/g$. Thus the number
of distinct sums is

$$
\#S(H_m z)=
\begin{cases}
m & e\nmid m,\\
(m+g)/2 & e\mid m/g,\\
m/2 & e\mid m\text{ and }e\nmid m/g.
\end{cases}
$$

This counts observed **points** too, since multiplying the mark by
the sum is injective on scalar residues. It is conditional on the
starting column. Replacing $z$ by $vz$ for a norm-one $v$ replaces
$h$ by $hv^{-2}$. Changing the start within $H_m z$ preserves the
count, while moving to another coset can change it. Computing $h$
as written uses known scalar coordinates.

## The 97/79 example

The starting column is $14+15j$ on both sides. The entries below
give subgroup order and number of distinct sums.

| Column | Reflection multiplier | Order | All sums distinct | Other cases |
|---|---|---:|---|---|
| A, order 97 | $78+44j$ | 49 | 1, 2, 7, 14 | 49 → 25, 98 → 50 |
| B, order 79 | $33+40j$ | 16 | 1, 2, 4, 5, 8, 10, 20, 40 | 16 → 8, 80 → 40 |

The order-40 orbit distinguishes every position even though the
order-16 orbit does not. Neither subgroup contains the other. The
order-40 subgroup has only three factors of two, so it excludes the
order-16 reflection multiplier.

Take the order-14 subgroup at A and the order-40 subgroup at B.
The paired sum distinguishes all $14\cdot40=560$ states in their
product. A single command has period at most 280 there.

**Optimality for this starting rectangle.** Even allowing coupled
subgroups of $C_{98}\times C_{80}$ cannot increase 560. A subgroup
whose order is divisible by 49 contains the entire order-49 part of
the ambient group, which is supported only at A. It includes the
element $(h_A,1)$ carrying the start to a different state with the
same paired sum. Likewise a subgroup whose order is divisible by 32
contains the full two-primary part $C_2\times C_{16}$, hence
$(1,h_B)$. Both are forbidden by injectivity. Since
$7840=2^5\cdot5\cdot7^2$, the remaining bound is
$2^4\cdot5\cdot7=560$. This concerns subgroups through this start,
not arbitrary subsets or other observation rules.

Run `python3 -Werror -m notes.209_code.factors`. It checks all 9408
and 6240 nonzero local columns against every divisor of 98 and 80
respectively, using actual point addition for the sum observations.
The coupled upper bound follows from the group argument above.
