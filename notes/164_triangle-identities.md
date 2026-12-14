# Triangle phase under inversion, rotation, translation and doubling

[Calibration](163_harmonic-calibration.md) · [Toolkit](../draft/frobenius_phase.py) ·
[Tests](164_code/identities.py)

Write $m>3$ for a split prime, $n=m^d$, $h=m^{d-1}$ and $T=T_d$.
Let $w$ be the chosen primitive cube root modulo $m$ and $W=T(w)$.
With the Frobenius unit $f$ of note 163, write $J(x)$ for the
exponent of the principal part modulo $h$. Then
$$
A(r)=J(1+T(r)),\qquad 1+T(r)=T(1+r)f^{A(r)}\pmod n.
$$
All ratios are in the base field. $A(-1)$ is undefined and $A(0)=0$.
The implementation marks a missing entry of an ordered triple with
`None`. A zero exponent and a missing phase have different meanings.

## Inversion, squaring and cubic rotation

Multiplication by $T(r)^{-1}$ contributes zero phase. Hence
$$
\boxed{A(1/r)=A(r)}\qquad(r\ne0,-1).
$$
Factor $1-X^2$ and $1+X^3$ at $X=T(r)$ to get
$$
A(r)+A(-r)=A(-r^2),\qquad
A(r)+A(wr)+A(w^2r)=A(r^3).
$$
Each formula requires every argument to avoid $-1$. Squaring the ratio
and doubling the point are distinct operations. The second identity
condenses three phases into one and discards their cyclic order.

Keep the ordered triple $a_i=A(w^i r)$ and take its three Fourier modes
in the exponent ring, with $W$ reduced modulo $h$:
$$
M_k=\sum_{i=0}^2 W^{-ki}a_i,\qquad
a_i=3^{-1}\sum_{k=0}^2 W^{ki}M_k\pmod h.
$$
The inverse exists since $3$ is a unit and $1+W+W^2=0$.

| Action | $M_0$ | $M_1$ | $M_2$ |
|---|---|---|---|
| $r\mapsto wr$ | $M_0$ | $WM_1$ | $W^2M_2$ |
| $r\mapsto1/r$ | $M_0$ | $M_2$ | $M_1$ |

Here $M_0=A(r^3)$. The difference $M_1-M_2$ changes sign under
inversion. If the two modes coincide, the triple loses this distinction.
This is a three-mode transform of **relative scalar phases**. The
32 modes of note 154 use affine samples and a different coefficient ring.

## Translation and doubling

Use the additive gap $B(r)=1+T(r)-T(1+r)$ modulo $n$. It is defined
even at $-1$, where it is zero. For a non-opposite pair convert both ways:
$$
B(r)=T(1+r)(f^{A(r)}-1),\qquad A(r)=J(T(1+r)+B(r)).
$$
The exact translation law is
$$
\boxed{B(r+1)=B(1)+T(2)B(r/2)-B(r).}
$$
Indeed the left side plus $B(r)$ telescopes to $2+T(r)-T(r+2)$.
In particular $B(2r)+B(2r+1)=B(1)+T(2)B(r)$. This determines the
sum of the two children, leaving their difference unspecified.

For a direct doubling formula put $C(a,b)=T(a)+T(b)-T(a+b)$.
If $a\ne0$ then $C(a,b)=T(a)B(b/a)$, and $C(0,b)=0$. Grouping
the edges $1,r,r$ in two ways gives
$$
\boxed{B(2r)=B(r)+C(1+r,r)-T(r)B(1).}
$$
So the extra ratio needed here is $r/(1+r)$ for $r\ne-1$. More
generally, for any increment $s$,
$$
B(r+s)=B(r)+C(1+r,s)-C(r,s).
$$
Taking $s=(w-1)r$ checks the rotation independently. Reflection also
gives $B(-1-r)=B(r)$ by oddness of $T$. The weights in the conversion
back to phase depend on the ratio. These are functional equations
linking several triangles, not autonomous updates from one exponent.

## A numerical orientation test

Use 79 at depth three with $w=55$, so exponents are modulo 6241.
The two ratios are inverses since $11\cdot36=1\bmod79$.

| $r$ | Ordered phases | $(M_0,M_1,M_2)$ | $A(r+1)$ | $A(2r)$ |
|---|---|---|---:|---:|
| 11 | (5135, 2819, 1763) | (3476, 2222, 3466) | 3324 | 2469 |
| 36 | (5135, 1763, 2819) | (3476, 3466, 2222) | 5533 | 3793 |

The first phase alone cannot predict translation, doubling or rotation.
The two other phases distinguish these inputs by their order.

## Can the triple itself be the state?

At 97 the ordered triple separates all 97 ratios already at depth two.
At 79 it gives 73 distinct triples at depth two and 79 at depth three.
These counts include the marked opposite cases. The wider survey compares
$U(r)=(1+T(r))/T(1+r)$ directly. Since $U=f^A$, equality of units
is exactly equality of phases for any choice of primitive calibration.

| Depth | Split primes from 7 through 2000 tested | Primes with a triple collision |
|---:|---:|---:|
| 2 | 148 | 46 |
| 3 | 148 | 1 |
| 4 | 148 | 0 |

The depth-three exception is 73 with $w=8$. Ratios 5 and 42 give
the same ordered units $(254479,254479,151768)$ modulo $73^3$.
The triples of their translates 6 and 43 differ. So do the triples of
their doubles 10 and 11. The depth-three triple thus cannot implement
either update universally. The depth-four sample gives no general bound.

### What is guaranteed with all depths?

Equality of the single phase at **every** depth forces two nonzero,
non-opposite ratios $r,s$ to be equal or inverse. Indeed, for the
compatible roots of unity $z=T_\infty(r), y=T_\infty(s)$, equality
of the relative units gives
$$
(1+z)/(1+y)=T_\infty(1+r)/T_\infty(1+s).
$$
The right side is a root of unity. Embed the number field generated
by these roots into the complex numbers. Then $|1+z|=|1+y|$,
so their real parts agree. On the unit circle this forces $y=z$
or $y=z^{-1}$. Reduction gives the claim.

For two coinciding triples, if $s=r^{-1}\ne r$, the second entries
would require $ws=(wr)^{-1}$, impossible since $w^2\ne1$.
Opposite edges identify themselves by the position of the missing entry.
Zero has all entries zero. A nonzero ratio with all phases zero at
every depth would need all three rotated ratios to be primitive cube
roots by note 162, impossible with only two roots. Thus the full
tower of ordered triples separates every ratio. For each fixed prime
some finite depth suffices by finiteness. This proof gives neither
a uniform depth nor an efficient inverse.

Run `python3 -Werror -m notes.164_code.identities`. The script checks
all ratios on 97/79 at depths 2–4 and selected symbolic inputs on
both sides of all four named k1 pairs at depth four. A supplied ratio
takes a constant number of phase evaluations, each costing
$O(d\log m)$ modular multiplications and $O(d)$ inversions. The survey
enumerates the field. No affine-only phase extractor is assumed.
