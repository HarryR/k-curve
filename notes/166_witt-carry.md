# Witt addition in Frobenius units

[Toolkit](../draft/witt_carry.py) · [Checks](166_code/witt.py) ·
[Affine carry](161_affine-carry.md) · [Calibration](163_harmonic-calibration.md)

The scalar gap is exactly the Verschiebung of the Witt addition tail.
To express the tail in the geometric units of note 161 we multiply the
**whole tail** by one invertible Witt vector. This also explains why
higher digits interact.

## Which Frobenius?

Use one component at a time, with $m=q$ or $p$ the order of the base
point group on that side. Our Witt ring is
$W_d(\mathbb F_m)\simeq\mathbb Z/m^d$. It lifts scalar labels. The
elliptic curve itself lives over the *other* prime field. The Witt
Frobenius on prime-field digits fixes them (with truncation for the
length-decreasing map). In contrast, $f$ below is the scalar by which
the curve's Frobenius acts on the selected torsion direction. The two
operations have different roles.

For the standard ghost polynomials, Teichmüller representatives and
Verschiebung see [Hesselholt, Lecture notes on Witt vectors](https://math.uchicago.edu/~drinfeld/Seminar-2019/Witt_vectors/Hesselholt%20on%20Witt%20vectors.pdf).
We use $[a]$ for a Witt representative in this note.

## Derive the sign and the whole tail

Write $[a]+[b]=(s_0,s_1,\ldots,s_{d-1})$, with $s_0=a+b$ in the
prime field. Over integer lifts the ghost equations read
$$
a^{m^k}+b^{m^k}=\sum_{i=0}^k m^i s_i^{m^{k-i}}.
$$
Solve over integers before reducing the coordinates. In particular
$$
s_1=\frac{a^m+b^m-(a+b)^m}{m}\pmod m.
$$
At step $k$ it suffices to compute modulo $m^{k+1}$ and retain each
previous $s_i$ modulo $m$. Changing its representative by a multiple
of $m$ changes the powered term by a multiple of $m^{k-i+1}$ before
the factor $m^i$. This gives the independent check in `ghost_sum`.

The last ghost equation modulo $m^d$ gives the prime-field realization
$\sum_i m^i T_d(s_i)$, where $T_d(x)=x^{m^{d-1}}\bmod m^d$.
Indeed only precision $d-i$ matters after multiplication by $m^i$.
The same last-ghost argument respects multiplication, and peeling off
successive Teichmüller digits gives its inverse. With $s=a+b$,
$$
B=T_d(a)+T_d(b)-T_d(s)=m\sum_{i=1}^{d-1}m^{i-1}T_d(s_i)\pmod{m^d}.
$$
So $B$ has coordinates $(0,s_1,\ldots,s_{d-1})$. The shift inserting
that zero is Verschiebung $V$. The sign agrees with note 161, which
subtracts the chosen lift of the sum from the sum of chosen lifts.

## Change units once, at full precision

Let $D=f-1=m u$ with $u$ invertible modulo $h=m^{d-1}$. Define
$$
\boxed{K_d(a,b)=u^{-1}(B/m)\pmod h,\qquad D K_d=B\pmod{m^d}.}
$$
The integer division removes exactly one factor of $m$. In Witt
coordinates this is $K_d=u^{-1}(s_1,\ldots,s_{d-1})$ in length $d-1$.
At depth two this recovers the point carry of note 161, the coefficient
$K_2$ multiplying the chosen base point. At greater depth we compute
scalar coefficients in the lifted module.

If $u$ has digits $(u_0,u_1,\ldots)$ and $K$ has digits
$(k_0,k_1,\ldots)$, multiplication yields
$$
s_1=u_0 k_0,\qquad s_2=u_0 k_1+u_1 k_0\pmod m.
$$
The next digit generally depends on the previous one. In particular
$k_1$ need not equal $s_2/u_0$.

For $s\ne0$ put $j=J_d(T_d(a)+T_d(b))$. This is $A_d(b/a)$ for
$a\ne0$. In the same units,
$$
K_d=T_d(s)\frac{f^j-1}{f-1}
=T_d(s)\left(j+\binom j2 D+\binom j3 D^2+\cdots\right)\pmod h.
$$
The quotient denotes a geometric sum for a nonnegative representative
of $j$, or cancellation of $m$ followed by unit division. Modulo $m$
only $sj$ remains. For $s=0$ the additive carry is zero and the
multiplicative phase is undefined.

## The same paired command on both sides

Take $a=1$ and $b$ the visible multiplier of $H^2$ in the common
orientation. We use depth four. Tuple entries are Witt digits in
increasing order, not ordinary base-$m$ digits.

| $m$ | $b$ | Witt sum | $u$ | $K_4$ | $j\bmod m^2$ |
|---:|---:|---|---|---|---:|
| 97 | 2 | (3, 93, 34, 70) | (51, 47, 27) | (76, 1, 73) | 381 |
| 79 | 11 | (12, 0, 18, 17) | (14, 49, 9) | (0, 69, 8) | 5135 |

On 97, $51\cdot76=93\bmod97$, then
$51\cdot1+47\cdot76=34\bmod97$. On 79 the first carry vanishes.
One level higher $14\cdot69=18\bmod79$ and $12\cdot65=69\bmod79$,
where $5135=79\cdot65$. Thus 18, 69 and 65 describe the same opening
in Witt, additive Frobenius and relative exponent units respectively.

## Associativity and transport

The additive coefficients satisfy
$K(a,b)+K(a+b,c)=K(b,c)+K(a,b+c)$ by telescoping. The digit pairs
for $(1+1)+2$ versus $1+(1+2)$ on 97 are

| Grouping | First carry | Second carry | Extra Witt carry from low digits |
|---|---|---|---:|
| Left | (32, 15) | (64, 30) | 66 |
| Right | (76, 1) | (20, 58) | 52 |

Both low digits total 96. The next digit is $15+30+66=111$ on the
left and $1+58+52=111$ on the right, hence 14 modulo 97.
Ordinary componentwise addition would give 45 versus 59.

For a CM command evaluating to $x$ with reduction $v$, multiplicativity
of $T$ gives $K(va,vb)=T(v)K(a,b)$. Each Witt digit scales by $v$.
Acting on an already retained gap instead gives $xK(a,b)$, which for
units equals $f^{J_d(x)}K(va,vb)$. The two operations coincide at
the first carry digit but can diverge later. Apply the same formulas
separately using the paired roots of note 163.

## Checks and cost

Run `python3 -Werror -m notes.166_code.witt`. We compare the integer
ghost recurrence with Teichmüller extraction for all 15,650 ordered
pairs on 97/79 at depth four. The script checks the note 161 coefficient,
relative phase conversion for nonzero sums, associativity with a third
input, and selected CM actions. Additional cases cover depths 2, 3 and
5 on the toy pair and depth four on both sides of all four named k1
pairs. The named tests use supplied scalars only.

Computing $K$ directly costs $O(d\log m)$ modular multiplications
and one inverse on residues of at most $d\log_2 m$ bits. Extracting
all its Witt digits by the supplied routine costs $O(d^2\log m)$
multiplications. The ghost recurrence is a slower independent check.
This identifies the algebra of the carry. It supplies no map from two
unlabelled affine points to their relative scalar.
