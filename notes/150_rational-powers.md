# Rational powers on the common grid

[Checks and root functions](150_code/powers.py) · [Orbit coordinates](129_k1-common-phase.md) · [Rotated doubling](146_lockstep.md)

## Two generators and a measurable twist

Let $m=qp$ be the common tick modulus for distinct primes $q,p$.
The additive grid has generator 1. Its invertible multipliers form

$$
U=(\mathbb Z/m)^\times\simeq C_{q-1}\times C_{p-1}
\simeq C_D\times C_g,\qquad D=\operatorname{lcm}(q-1,p-1),
\quad g=\gcd(q-1,p-1).
$$

Here $g\ge6$, so one multiplier cannot visit all units. We choose
$A$ of maximum order $D$ and an independent $B$ of order $g$.
Each unit is uniquely $A^nB^j$. Call $j$ the twist in this basis.
It measures the orbit under $A$. It is a relative multiplier
coordinate, distinct from the sextic twist of a curve equation.

On 97/79, secp192k1 and secp256k1 the same basis works:

$$
A=H=(6+3\lambda,6+3\beta),\qquad B=(1,-\beta^2).
$$

$B$ fixes the entire outer component. Its square rotates the
companion by $\beta$ and its cube negates the companion. Thus it
gives actual representatives for the six classes from note 129.
On secp256k1 its index in that note's numbering is 1.
For secp160k1 use $A=H$ and
$B=(-1,\beta^2 2^{(p-1)/5})$. On secp224k1 the original $H$
has order $D/3$. We use $A=H(1,144)$, keeping the outer motion,
and $B=(-\lambda^2,1)$. These basis choices affect the indices.

## Reading part of the winding for free with the twist

Factor $D=SR$ with $S$ containing all powers in $D$ of primes
dividing $g$, so $\gcd(R,g)=\gcd(R,S)=1$. Repeatedly dividing
$D$ by its gcd with $g$ until coprime gives $R$. For a supplied
tick $t$ look up

$$
t^R=A^{iR}B^{jR},\qquad 0\le i<S,\quad 0\le j<g.
$$

This reveals $i=n\bmod S$ and the whole twist. The script verifies
the order of $A$ with the known factors, $B^g=1$, and all $Sg$
table entries distinct. This proves independence since projecting
to these small factors preserves the order of $B$. The remaining
factor $r=t A^{-ei}B^{-j}$ has $r^R=1$, with
$e=R(R^{-1}\bmod S)$. Keeping the projector $e$ avoids a carry
into the remaining factor. Multiplication adds the two short
coordinates and multiplies the residual ticks.

| Pair | $S$ | $g$ | Table size | Bits of $R$ | $(i,j)$ for ordinary doubling |
|---|---:|---:|---:|---:|---|
| 97/79 | 96 | 6 | 576 | 4 | (2,4) |
| secp160k1 | 30 | 30 | 900 | 311 | (5,27) |
| secp192k1 | 12 | 6 | 72 | 378 | (1,3) |
| secp224k1 | 36 | 6 | 216 | 441 | (13,2) |
| secp256k1 | 192 | 6 | 1152 | 502 | (128,4) |

This is a small table on these pairs. There is no general bound
making $Sg$ small. The input is the unit tick or both labels.
An affine outer point supplies neither the inner label nor its
own scalar. Even an outer scalar leaves all six twists possible
on the pairs with $B=(1,-\beta^2)$.

## The rational exponent as an equation

For reduced $a/b$, $b>0$, solve $z^b=t^a$. When $\gcd(b,R)=1$
the residual solution is $r^{a b^{-1}\bmod R}$. Solve

$$
bu=ai\bmod S,\qquad bv=aj\bmod g
$$

and combine each pair with the residual solution using $A^{eu}B^v$.
The method `powers` returns the entire set. There are either zero
or $\gcd(b,S)\gcd(b,g)$ answers in this case.

For a consistent single choice inside $\langle t\rangle$, `coherent`
removes all primes dividing $b$ from $D$ to give $D'$. If $t^{D'}=1$,
return $t^{a b^{-1}\bmod D'}$. Otherwise the reduced fraction has
no solution in $\langle t\rangle$, although there may be solutions
in $U$. This construction needs no winding index. The unique roots
compose for denominators coprime to the order of the original tick.

### Following the four square roots on 97/79

Here $A=5543$, $B=2426$, $D=1248$ and $2=A^{98}B^4\bmod7663$.
The four square roots have the four independent sign choices:

| Tick | Outer | Inner | $n\bmod96$ | Twist |
|---:|---:|---:|---:|---:|
| 2993 | 83 | 70 | 49 | 5 |
| 3090 | 83 | 9 | 49 | 2 |
| 4573 | 14 | 70 | 1 | 5 |
| 4670 | 14 | 9 | 1 | 2 |

$H=(14,13)$ squares to $(2,11)$, explaining its absence. No
fourth root of ordinary doubling exists. The rotated doubling of
note 111 is $2B^2=(2,31)=A^{98}$, with twist zero. Of its four
square roots two stay in the zero-twist orbit.

### Unlimited halving on secp256k1

Ordinary doubling has coordinates $(128,4)$, corrected doubling
$2B^2$ has $(128,0)$. Both coordinates in either case have odd
order in $C_{192}\times C_6$, and $R$ is odd. Thus either
multiplier admits a unique odd-order square root, indefinitely.
On this branch ordinary doubling alternates twists $4,2,4,2,\ldots$.
Corrected doubling stays at zero. Neither admits a cube root since
$3u=128\bmod192$ has no solution. Both have 128 distinct 64th roots
in the whole unit group. Only one in each set has odd order.

A fractional step here is a root of a **multiplier under composition**.
It differs from halving a point under addition. These choices give
reversible steps on supplied lifts. They do not recover a lost lift.

Run `python3 -Werror -m notes.150_code.powers`. It compares every
unit of 97/79 against exhaustive root sets for denominators 2, 3,
6 and 7, checks all five bases, and verifies 64 successive coherent
halvings on each of the two secp256k1 multipliers.
