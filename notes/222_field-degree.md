# How far does the exponent descend in the other fields?

[Note 221](221_exponent-tape.md) counted bits in a tape. Here the
quantity being reduced is the extension degree needed to represent a
root of unity. Write $p$ for the coordinate prime and $q$ for the
prime point order on each curve.

## The degree test

For a primitive $m$th root $z$ in characteristic coprime to $m$,
Frobenius sends $z^j$ to $z^{rj}$ over $\mathbb F_r$. Thus

$$[\mathbb F_r(z^j):\mathbb F_r]
=\operatorname{ord}_{m/\gcd(m,j)}(r),$$

with degree one for the identity. Indeed the first return is the
least positive $d$ with $m\mid j(r^d-1)$. The table uses $j=1$.
The order-63 column is the least common multiple of the other two.

| Base | $r\bmod9$ | Order 7 | Order 9 | Order 63 |
|---|---:|---:|---:|---:|
| Binary | 2 | 3 | 6 | 6 |
| secp160k1 coordinate | 7 | 1 | 3 | 3 |
| secp160k1 scalar | 4 | 3 | 3 | 3 |
| secp192k1 coordinate | 7 | 1 | 3 | 3 |
| secp192k1 scalar | 4 | 6 | 3 | 6 |
| secp224k1 coordinate | 1 | 1 | 1 | 1 |
| secp224k1 scalar | 4 | 6 | 3 | 6 |
| secp256k1 coordinate | 7 | 1 | 3 | 3 |
| secp256k1 scalar | 7 | 6 | 3 | 6 |

## The cubic reduction and the missing digit

Each of these odd fields contains a primitive cube root $\beta$.
Consequently

$$\Phi_9(X)=(X^3-\beta)(X^3-\beta^2).$$

For $r\equiv4,7\pmod9$ each cubic is irreducible. Choose
$\zeta^3=\beta$. The primitive exponents have two Frobenius orbits,

$$\{1,4,7\},\qquad\{2,5,8\}.$$

The choices 4 and 7 give opposite cyclic orders. For $z=\zeta^j$
primitive the conjugates are $z,\beta z,\beta^2z$. Their sum is zero
and their product is $z^3=\beta^j$. So even the whole minimal
polynomial identifies only $j\bmod3$. With that label available,
one trit selects a conjugate relative to the chosen root.

For example the [secp256k1 binary ratio](218_cm-norm-issue.md) is
$T^4$. Under the chosen group identification $T\mapsto\zeta$, the
exponents 1, 4 and 7 all give the same cubic. In the secp224k1
coordinate field the cubic instead splits into three linear factors.
The exponent is still needed to select a root.

## A different reduction in characteristic two

For $u=T^j$ in the order-nine subgroup, the trace down to
$\mathbb F_8$ is $s=u+u^{-1}$, since $8\equiv-1\pmod9$.
The polynomial $X^2+sX+1$ recovers the unordered pair of exponents
$\{j,-j\}$. For primitive phases the cubic label $j\bmod3$ selects
exactly one member. Across all nine phases the only remaining
ambiguity is $\{3,6\}$. This works because inversion and reduction
modulo three partition the exponents differently.

## Cost and calibration

Identifying cyclic groups by choosing generators preserves multiplication.
There is no field embedding between these characteristics. Even fixing
$T^3\mapsto\beta$ leaves three possible images of $T$. Choosing another
one permutes the conjugate labels.

For a tape of primitive phases with the cubic label already available,
three possibilities remain per entry. A block of $N$ arbitrary choices
therefore needs $\lceil N\log_2 3\rceil$ bits at fixed length. If only
the Frobenius orbit matters, the cubic label alone suffices in the
degree-three case. A lower extension degree does not itself reduce
the bit cost of an exact exponent, and a large prime-field coefficient
can cost more than the entire six-bit binary representation.

[Check all degrees, cubic orbits and binary ambiguities](222_code/degrees.py)
with `python3 -m notes.222_code.degrees`.
