# Addition through the common torus

[Implementation](../draft/cover.py) · [Checks](125_code/addition.py) ·
[Matching the grids](124_matching-the-grids.md)

The common torus admits an exact addition law with **both curve
projections additive**. We can also fold the answer back to a lifted
inner grid of 97 states. On that grid the outer law survives exactly,
and a carry records how far the nearest inner site moved from the
ordinary inner sum.

## What has to travel with the point?

Keep the orientation of [note 123](123_inside-out.md). Write
$L=\rho\Pi$, $\Pi-\rho=1$, and use the shortest Eisenstein
representatives. For any address $z$ modulo $L$, define

$$
r=z\bmod\rho,\qquad a=r\bmod\Pi,\qquad
b=(r-\operatorname{lift}_\Pi(a))/\Pi,\qquad e=(z-r)\bmod\Pi.
$$

Here $a,e$ are field residues modulo $p$ and $b$ is an Eisenstein
integer. The three coordinates in `CoverState` have distinct roles.

| Field | Meaning |
|---|---|
| `center` $a$ | Inner label nearest the outer site |
| `branch` $b$ | Which outer site above $a$ |
| `offset` $e$ | Difference between the actual and nearest inner labels |

The pair $(a,b)$ recovers $r=\operatorname{lift}_\Pi(a)+\Pi b$.
The allowed branches satisfy $r\bmod\rho=r$. [Note 112](112_paired-domains.md)
bounds $b$ by zero or a unit, so seven local checks suffice. On this
grid 61 inner sites have one lift and 18 have two. One bit suffices
where a choice is needed. The implementation stores the actual direction.

The full address is $z=r-\rho e\pmod L$ because $-\rho$ vanishes
modulo $\rho$ and equals 1 modulo $\Pi$. Its two point labels are

$$
\boxed{(r\bmod\rho,\ a+e\bmod p).}
$$

Thus the 97 lifted states each carry a freely chosen inner offset in
$\mathbb F_{79}$, giving 7,663 distinct common states.

## One crossing, two equal and opposite corrections

For two inputs write $r_1+r_2=r_3+\rho q$ with $r_3$ centered.
The quotient $q$ is zero or one of the six units by the hexagon bound.
Write $[q]_\Pi$ for its inner residue. Addition is

$$
\begin{aligned}
a_3 &= a_1+a_2+[q]_\Pi,\\
e_3 &= e_1+e_2-[q]_\Pi,\\
b_3 &= (r_3-\operatorname{lift}_\Pi(a_3))/\Pi.
\end{aligned}
$$

The first two equations are in the inner field. On adding them the
carry disappears exactly. The outer projection is $r_3$ by construction.
In normalized common angles, recentering translates by $-q/\Pi$.
This translation is in the kernel of the outer projection. The offset
retains the opposite translation.

This gives two operations from one computation.

* Keep the complete result of `cover.add` to add on the common torus.
  Both ordinary curve additions commute with projection.
* Take `result.centered()` to add on the lifted inner grid. This sets
  the offset to zero. It gives the outer group law on 97 states.
  The visible nearest inner label includes the carry.

Changing parentheses is harmless. The total quotient removed from
$r_i+r_j+r_k$ depends only on the sum and its unique centered remainder.
Hence the exact Eisenstein identity

$$
q(i,j)+q(i+j,k)=q(j,k)+q(i,j+k)
$$

holds before any field reduction. This is the cocycle identity for the
carry. The full sum and its centered projection are associative.

## The two branches at 36

For the point $[36]S=(82,92)$ the inner lift is $5+2\omega$. The two
outer states are $X$ with $r_X=-5-5\omega$ (outer 14, branch $1+\omega$)
and $Y$ with $r_Y=5+2\omega$ (outer 75, branch zero). Start with both
offsets zero.

| Sum | Outer label | $q$ | Nearest inner label | Offset | Actual inner sum |
|---|---:|---|---:|---:|---:|
| $X+X$ | 28 | $1+\omega$ | 49 | 23 | 72 |
| $X+Y$ | 89 | 0 | 72 | 0 | 72 |
| $Y+Y$ | 53 | $-1-\omega$ | 16 | 56 | 72 |

All three actual inner sums give $[72]S=(3,56)$. The different
nearest labels record the three outer results. To make successive
steps additive on both curves, keep the offset between steps.

## Why the common grid is minimal

A 97-element group cannot project additively onto a group of order 79.
The 18 extra branch positions alone cannot fix that. More generally,
a finite group mapping onto both groups has order divisible by both
primes, hence by 7,663. The common group attains this lower bound.

There is also a direct walk argument. After 97 simultaneous unit
translations the outer site is zero, the nearest inner label is zero
and the offset is $97\bmod79=18$. Repeating that closed outer circuit
adds another 18 to the offset. As 18 generates the inner group, all
79 offsets occur above the same outer site. This is the extra winding
needed for exact simultaneous addition.

## Verification

```sh
python3 -Werror -m notes.125_code.addition --example
python3 -Werror -m notes.125_code.addition
```

The experiment round-trips all 7,663 common states, compares all
9,409 centered input pairs with ordinary point addition on both
curves and checks the carry identity on 912,673 ordered triples.
Of the pairs, 5,485 have no carry and 654 cross in each direction.
The triple test uses the exact quotients, so it applies to arbitrary
offsets. The same checks run on the 13 by 7 cover. No enumeration
is needed by the addition rule itself.
