# A question about the binary Φ₉ observation and Cheon’s two cases

In [your post on generator provenance](https://rickmark.me/blog/concealment-not-security-free-generator/),
you ask what would connect the binary factor to the curve arithmetic.
I found an exact split on the binary side and a small counterexample
that narrows what such a connection could look like.

Let $R(x)$ be the polynomial formed from the bits of the canonical
abscissa, reduced modulo $T^6+T^3+1$. Since 2 has order 6 modulo 9,
this polynomial is irreducible over $\mathbb F_2$. So the remainder
lives in $\mathbb F_{64}$, a quadratic extension of $\mathbb F_8$.
For any **nonzero** remainder $z$ the two maps

$$a=z^9,\qquad b=z/z^8$$

give a norm in the order-7 group and a rotation in the order-9
norm-one group. The inverse is $z=a^4b^5$. This is an exact split
because 7 and 9 are coprime. The observed half-generator remainder
is **zero**, where the rotation is undefined. It is the class of
$T$ that has order nine, not the half-generator reading.

I tested whether the curve’s order-three CM action could at least
descend to a function of this remainder. Take $H=G/2$ and the
abscissa $73=\mathtt{0x49}$, which lifts on both curves. Both inputs
have remainder zero. Here are the remainders in hex after the two
nonidentity CM rotations, using the [toolkit orientation](../draft/curve.py).

| Curve | From $x(H)$ | From 73 |
|---|---|---|
| secp224k1 | 26, 3e | 07, 06 |
| secp256k1 | 13, 28 | 1d, 0b |

So even with the curve fixed, the six-bit remainder alone cannot
predict the next remainder under CM rotation. Reversing the choice
of CM root exchanges the two entries in each cell.

The analogy with [Cheon’s two cases](https://www.math.snu.ac.kr/~jhcheon/publications/2010/StrongDH_JoC_Final2.pdf)
is the split between $r-1$ and $r+1$. In Cheon’s setting $r$ is the
prime **point order**, and the auxiliary inputs encode powers of the
same unknown scalar. Here 8 is a **field size**. The binary split
supplies neither those inputs nor a map to the curve’s scalar field.

**Is there an independently motivated feature of the generator
construction that would predict which CM orientation was selected?**
A useful test would be to fix that feature before examining another
set of candidates and see whether it distinguishes the binary filter
from the [first common lift](215_binary-filter-reply.md). Both select
the observed low nibble on these two curves.

[Reproduce the split and the counterexample](216_code/bridge.py) with
`python3 -Werror -m notes.216_code.bridge`.
