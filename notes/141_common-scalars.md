# Three scalar decompositions and the half-period reflection

[Toolkit](../draft/cover.py) · [Experiment](141_code/scalars.py) · [Integer phase](129_k1-common-phase.md) · [Winding criterion](140_global-winding.md)

## One scalar for the marked pair

Choose generators $G,S$ on the outer and inner curves of distinct prime
orders $N,p$. The pair $(G,S)$ has order $C=Np$. Its multiples cover
the entire finite grid on the common torus exactly once.

$$
[t](G,S)=([k]G,[a]S),\qquad k=t\bmod N,\quad a=t\bmod p.
$$

A given pair of labels has the unique common scalar

$$
t=a+p(p^{-1}\bmod N)(k-a)\pmod C.
$$

This is the [integer tick](129_k1-common-phase.md). Adding ticks adds
points. Multiplying ticks composes scalar actions. The scalar ring
$\mathbb Z/C$ has zero divisors. A multiplier is invertible precisely
when neither projected label vanishes.

The table gives exact unsigned widths for residues, computed as the bit
length of the modulus minus one, i.e. $\operatorname{bitlength}(C-1)$
for the common tick. The last two columns concern the specific
multiplicative walk $H=6+3\omega$. Its position from tick 1 after $j$
steps is $t=h^j\bmod C$, with $h$ the tick of $H$ and $D$ its order.

| Outer curve or $(N,p)$ | Outer bits | Inner bits | Common bits | Bits for $j\bmod D$ | Sign flipped at $D/2$ |
|---|---:|---:|---:|---:|---|
| $(97,79)$ | 7 | 7 | 13 | 11 | outer |
| $(1447,1483)$ | 11 | 11 | 22 | 19 | outer |
| secp160k1 | 161 | 160 | 321 | 316 | inner |
| secp192k1 | 192 | 192 | 384 | 382 | outer |
| secp224k1 | 225 | 224 | 449 | 444 | inner |
| secp256k1 | 256 | 256 | 512 | 510 | outer |

For secp256k1, the 510-bit exponent locates a step within a chosen
orbit. There are six such orbits with both components nonzero, plus
the axes and origin outside those orbits. The 512-bit tick covers all
these states. A single outer point still has only $p$ possible lifts.

## Two ways to see the scalar relation

**Integer wraps.** Take canonical $0\le t<C$ and write
$t=k+Nw=a+pv$. The outer and inner wrap counts obey

$$
a-k=Nw-pv,\qquad
w=(a-k)(N-p)^{-1}\bmod p,\quad
v=(a-k)(N-p)^{-1}\bmod N.
$$

The prime gap is the increment of the inner label when the outer
additive clock returns. In the larger toy, each extra 1,447 ticks moves
the inner label by $-36\bmod 1483$. This is independent of the ordering
in which $H$ visits these lifts.

**Short lattice representatives.** With $\rho=\pi-1$ and $L=\rho\pi$,
use nearest Eisenstein remainders in the shared orientation.

$$
r=k\bmod\rho,\qquad s=a\bmod\pi,\qquad z=t\bmod L.
$$

The ordinary outer GLV pair is the coefficient pair of $r$. The inner
curve's own GLV pair is that of $\bar s$, since its annihilator is
$-\bar\pi$. Both curves and the common grid therefore have two short
signed coefficients. Their norms are bounded respectively by $N/3$,
$p/3$ and $Np/3$. The common pair has roughly twice the bit width per
coefficient of either local pair when the primes have similar size.

The [two projectors](134_scalar-action.md) are $\pi\mapsto(1,0)$ and
$-\rho\mapsto(0,1)$. Thus we can recombine the two **short** pairs with
one lattice carry $q$.

$$
\boxed{z=\pi r-\rho s-Lq},\qquad
\frac zL=\frac r\rho-\frac s\pi-q.
$$

Here $q$ centers the difference of the two local phases. It differs
from the integer wrap counts and from the carry for adding two outer
addresses in [note 125](125_addition-through-the-cover.md).

## The walk itself supplies the projectors

Set $J=h^{D/2}\bmod C$. Since $J^2=1$, each projection has sign $+1$
or $-1$. In both toys and on secp256k1 they are $(-1,+1)$. Thus halfway
around this walk we see $(-P,Y)$ from $(P,Y)$. Since 2 is invertible,

$$
\frac{1-J}{2}=\pi,\qquad \frac{1+J}{2}=-\rho\pmod L
$$

under the tick-to-address identification. These projectors select
$(P,O)$ and $(O,Y)$ respectively. On the two rows where the inner
sign flips, exchange the formulas. This identity requires a mixed
sign at the half period. A simultaneous negation would give no split.

## Two visits worked through

The original [seed 3](128_seeded-construction.md) and a second pair
with the opposite sign of $N-p$ both satisfy the following conditions
in the toolkit orientation, as does secp256k1.

- The outer and inner orders of $h$ are $M=N-1$ and $T=(p-1)/2$.
- Their gcd is 3, giving $D=(N-1)(p-1)/6$ and $(p-1)/6$ visits per outer point.
- The embedding degree $\operatorname{ord}_N(p)$ is $(N-1)/6$.

The second example has $\pi=38+39\omega$, $\rho=37+39\omega$ and
$L=-115+1404\omega$. The outer curve is $y^2=x^3+2$ over
$\mathbb F_{1483}$ with $G=(2,708)$. The inner curve is $y^2=x^3+243$
over $\mathbb F_{1447}$ with $S=(3,439)$. Here $C=2145901$,
$h=1343487$ and $D=357162$. Compare steps $4$ and $4+M$.

| Quantity | Step 4 | Step 1450 |
|---|---:|---:|
| Common tick $t$ | 288931 | 332341 |
| Outer label $k$ | 978 | 978 |
| Inner label $a$ | 1229 | 149 |
| Integer wraps $(w,v)$ | $(199,194)$ | $(229,224)$ |
| Outer $r$ | $1-13\omega$ | $1-13\omega$ |
| Inner $s$ in shared axes | $19+7\omega$ | $-7-4\omega$ |
| Carry $q$ | $-1$ | $0$ |
| Centered common $z$ | $729\omega$ | $648+317\omega$ |
| Outer point | $(1114,1437)$ | $(1114,1437)$ |
| Inner point | $(141,25)$ | $(118,507)$ |

The difference is 30 outer wraps. The change of inner scalar is exactly
$30(-36)=-1080$. In the first column $\pi r-\rho s=115-675\omega$.
Adding $L$ centers it at $729\omega$.

## How much of the visit does the carry distinguish?

Write $x=r/\rho$, $y=s/\pi$ and $d=z/L$. All three lie strictly inside
the unit lattice's Voronoi hexagon. To see why there are no ties, let
$b/B$ be any of these three fractions, $m=\operatorname{Norm}(B)$,
and $A+F\omega=b\bar B\bar u$ for a unit $u$. A side tie would give
$2A-F=m$. Since $m$ divides the norm of $A+F\omega$, it also divides
$(2A-F)^2+3F^2$. Here $m$ is squarefree and coprime to 6, so $m$ divides
both $F$ and $A$. Then $b/B$ is a lattice point. The only lattice point
in the hexagon is its center, which has no tie.

Since $q=x-y-d$ and all three magnitudes are at most $1/\sqrt3$,
with equality excluded by norms prime to 3, $|q|<\sqrt3$. Hence
$q$ is zero or one of the six units. For a fixed outer label, a
nonzero $q=u$ requires

$$
\operatorname{Re}(x\bar u)=1+\operatorname{Re}((y+d)\bar u)>0.
$$

At most one unit from each opposite pair can occur. Including zero,
there are **at most four possible carries for any fixed outer label**.

The experiment counts the full additive grid and the entire orbit from
tick 1. The two triangles are $U=\{1,\omega,\omega^2\}$ and $-U$.
Entries for triangles count each individual direction.

| Pair | Domain | Zero | Each $u\in U$ | Each $u\in -U$ |
|---|---|---:|---:|---:|
| 97/79 | 7,663 ticks | 4,435 | 538 | 538 |
| 97/79 | 1,248 motion steps | 717 | 99 | 78 |
| 1447/1483 | 2,145,901 ticks | 1,252,063 | 148,973 | 148,973 |
| 1447/1483 | 357,162 motion steps | 208,020 | 24,951 | 24,763 |

The grid is invariant under all six unit rotations. Each walk contains
the threefold rotation $h^{D/3}$ but lacks simultaneous negation. This
explains the equality within each triangle and permits different counts
between triangles. For the 247 visits to outer label 978 the counts at
$q=0,\omega^2,-\omega,-1$ are respectively **142, 63, 28, 14**.

The carry uses both supplied labels. Even if independently observed,
it gives at most two bits at fixed $k$. This limits its value as a
historical winding measurement. Recombination and decomposition of a
known tick cost polynomial time in $\log C$ using modular inversion and
a constant number of lattice reductions. Exhaustive counting costs
$O(C)$ iterations and serves only to check the toy examples. There is
no affine-to-scalar inversion in these operations.

Run `python3 -Werror -m notes.141_code.scalars` to reproduce the
tables. The script uses integer comparisons for the exhaustive counts
and independently checks selected ticks against lattice rounding,
the native GLV decompositions and both affine projections. At named
sizes it checks the identities and widths without an orbit sweep.
