# Rational rotations on the common multiplier group

[Toolkit](../draft/norm_one.py) · [Tests](158_code/rotations.py) ·
[Split primes](157_prime-harmonics.md) · [Harmonics](154_coupled-harmonics.md)

## A rational angle for any pair of unit actions

Take $\omega^2+\omega+1=0$ and a rational direction $[a:b]$.
The corresponding norm-one number is
$$
u(a,b)=\frac{a+b\omega}{a+b\omega^2}.
$$
Its complex argument is twice that of $a+b\omega$. Conjugation
inverts the rotation. Every rational norm-one number occurs:
for $u\ne-1$ choose $z=1+u$, so $z/\bar z=u$. For $-1$ use
$z=1+2\omega$. Two nonzero choices differ by a rational factor.
Multiplication before taking the ratio gives the projective law
$$
[a:b]\cdot[c:d]=[ac-bd:ad+bc-bd].
$$

At a split prime $m$, choose a root $r$ of the cubic equation
$r^2+r+1=0$. The two evaluations are $a+br$ and $a+br^2$.
Exclude their zeros. Reduction gives the quotient of these two
values in $\mathbb F_m^\times$. To request any multiplier $v\ne0$,
choose
$$
[a:b]=[r-vr^2:v-1]\pmod m.
$$
The numerator evaluates to $v(r-r^2)$ and the denominator to $r-r^2$.
Apply this independently at $(q,\lambda)$ and $(p,\beta)$, then
combine $a$ and $b$ separately by CRT. The resulting rational
rotation has exactly the requested pair of reductions.

This gives an exact parametrization of common **unit actions**.
The rational group surjects onto the product of the two unit groups
when restricted to directions valid at both primes. It does not cover
the zero components. The complex angle is not determined by the
finite action: changing either coefficient by multiples of $pq$
can change the angle while preserving both reductions. Multiplication
commutes with reduction but a chosen lift need not preserve products.

## Following the chord example's two marks

On the 97/79 pair the marks are $G=(50,5)$ and $S=(1,43)$.
Here $\lambda=35$ and $\beta=55$. Choosing $b=79$ fixes the
companion whenever $a$ is a unit modulo 79.

| Direction | Pair of multipliers | Image of the two marks |
|---|---|---|
| $[67:79]$ | $(14,1)$ | $((25,67),(1,43))$ |
| $[14:79]$ | $(2,1)$ | $((78,9),(1,43))$ |
| $[-9:79]$ | $(-1,1)$ | $((50,74),(1,43))$ |

The first direction squared has the same two reductions as the
second, since $14^2=2\bmod97$. Their rational rotations differ.
The original paired $H$ acts by $(14,13)$, so the first example
only follows $H$ on the outer curve.

```python
from draft import SeededWalk
from draft.norm_one import Rotation

E = SeededWalk(3).cover.pair.curve
u = Rotation(67, 79)
assert u.labels(E) == (14, 1)
assert (u*u).labels(E) == (2, 1)
assert u*u != Rotation(14, 79)
assert Rotation.lift(E, 14, 13).labels(E) == (14, 13)
assert u*u.inverse() == Rotation(1)
```

The lift takes a constant number of modular operations and a CRT
inverse. It needs the two desired multipliers. For repeated steps
the finite reductions can be powered directly. Unreduced rational
products can have growing coefficient lengths.

## Can the affine tangent choose the direction?

Try $t=d(P)/d(G)$ with $d=-2y/x^2$. Use the Cayley parametrization
$$
u_t=\frac{1+t(1+2\omega)}{1-t(1+2\omega)}.
$$
Over $\mathbb F_p$ this is a fractional linear change of $t$, with
two exceptional inputs $1+3t^2=0$ excluded for unit actions.
Negation sends $t$ to $-t$ and inverts the angle. Two problems
remain. The coordinate $t$ specifies a residue only at $p$, and
it already has collisions between different rows of note 153.

Write $P_{i,j}=[2^j]\tau^i G$. Here $i$ indicates the projected
row and $j$ counts doublings from that row's own starting point.

| $q$ | Same normalized tangent | First $(i,j)$ | Second $(i,j)$ |
|---:|---:|---:|---:|
| 2096449 | 1909513 | (5,7) | (6,35) |
| 2527297 | 1299439 | (0,62) | (10,128) |

These witnesses rule out every decoder using only this tangent value
on the respective controls, including every fixed choice of integer
representative. The common rotation by itself does not choose a missing
companion coordinate.

## The other conjugation and the missing sign

Eisenstein conjugation exchanges the two reductions over a single
split prime. In the harmonic field $\mathbb F_{p^2}$, conjugation
instead means Frobenius $x\mapsto x^p$. These give different tori.
The split group has order $p-1$ and the quadratic extension's
norm-one group has order $p+1$.

Take $x=Z_1(P)$ from note 154, so $x(WP)=\zeta x(P)$ with
$\zeta$ of order 32. The tempting quotient $x/x^p$ rotates by
$\zeta^{1-p}$, of order 16 on both controls and secp256k1.
The opposite samples $x$ and $-x$ coincide. At $p=15\bmod32$,
even the entire norm-one group lacks an element of order 32.

There is a short normalization retaining the sign. For $p=7\bmod8$,
write $N=x^{p+1}$ and set
$$
B(x)=xN^{-(p+1)/4}.
$$
The norm of $B$ is $N^{-(p-1)/2}=\pm1$. The exponent $(p+1)/4$
is even, so $B$ fixes all elements of norm $\pm1$ and is idempotent.
Both residues $p=15,31\bmod32$ give $N(\zeta)=\pm1$, hence
$$
B(\zeta x)=\zeta B(x),\qquad B(-x)=-B(x).
$$
For $p=15\bmod32$, the norm switches sign on each step. This is
exactly the alternating channel of note 154. The extra sign permits
a 32-step rotation. It does not fix its starting angle.

| $q$ | Doubling columns | Distinct $x/x^p$ on row zero | Distinct $B(x)$ on row zero |
|---:|---:|---:|---:|
| 2096449 | 10919 | 10894 | 10905 |
| 2527297 | 13163 | 13135 | 13145 |

On the second control, as on secp256k1, $s=(p^2-1)/32$ is odd.
Raising to $s(s^{-1}\bmod32)$ projects onto $\mu_{32}$ while fixing
$\zeta$. On the second control the projection of $B(x)$ visited **all
32 labels on one row**, with counts from 358 to 460. Thus the full
rotation survives and the doubling drift survives too. Computing
the harmonic takes the short 32-point circuit and normalization
takes $O(\log p)$ field multiplications. No inverse scalar map or
doubling-invariant phase follows from this test.

Run `python3 -Werror -m notes.158_code.rotations`. It checks all 7,488
unit pairs on 97/79, selected unit actions on the four named curves,
and tangent collisions and harmonic behavior on the two controls.
The field-size argument applies on secp256k1. The measured counts
are for the controls only.
