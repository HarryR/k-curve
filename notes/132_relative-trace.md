# Tracing Q = [a]G + [b]R from a marked point

[Checks](132_code/trace.py) · [Common phase](129_k1-common-phase.md) ·
[Addition on the cover](125_addition-through-the-cover.md)

Assume $G$ generates the prime-order outer group of order $N$ and
$a,b$ are known integers. We can work with the affine points directly.
The relation defines a map $F(X)=[a]G+[b]X$ with $F(R)=Q$.
It specifies one possible step between the endpoints. A historical path
would need to be recorded separately.

## What can be measured from the outer points?

First check $Q-[b]R=[a]G$. For $b\\ne1\\pmod N$, calculate the fixed point

$$
C=[a(1-b)^{-1}\\bmod N]G.
$$

Then $F(C)=C$ and $Q-C=[b](R-C)$. The displacement from the center
is a point we can compute without knowing the label of $R$.
Iteration gives $F^j(R)=C+[b^j](R-C)$ for $j\\ge0$.
For $b=1$ the motion is translation by $[a]G$. For $b=0$ it is constant.

A trace of $F$ from $G$ gives the reference trajectory $U_j=F^j(G)$.
Alongside it let $V_j=F^j(R)$. Subtracting cancels the translation.

$$
V_j-U_j=[b^j](R-G).
$$

In particular the first step compares $Q$ directly with $[a+b]G$.
If $b$ is nonzero modulo $N$ and $R\\ne G$, the relative trace has period
$\\operatorname{ord}_N(b)$. The relative point at each step is determined
by the initial displacement.

## Transporting an existing relation

Another experiment applies the same observation schedule
$T_i(X)=[u_i]X+[v_i]G$ to both endpoints, with $G$ fixed as the unit.
Doubling, the CM rotation, $H$ and translations all fit this form.

$$
T_i(Q)-[b]T_i(R)=[a u_i+(1-b)v_i]G.
$$

The residual is completely predicted by the schedule. If one also moves
the reference, subtract $[a]T_i(G)$ to obtain $[(1-a-b)v_i]G$.
When the schedule is linear this last residual vanishes.

Writing $R=[r]G$ and $Q=[q]G$ gives $q-br=a\\pmod N$.
The signed points have unique labels. The transported equations are
multiples of this same equation after accounting for the known offsets.
They supply no second independent scalar constraint. A match to a
recorded point with known label, or a separately measured calibrated
phase, would anchor one of the two labels.

## What a recorded common phase adds

On the cover take $t_G=1$ and keep $a,b$ as the actual integers used in
the trace. For lifts of the two points,

$$
t_Q-a-bt_R=Nw\\pmod{Np},\\qquad w\\in\\mathbb Z/p.
$$

The outer relation guarantees divisibility by $N$. From recorded ticks
we can read $w$ by reducing the difference modulo $Np$ and dividing by
$N$. The value measures the change of inner sheet relative to the
chosen lift of $F$. A compatible trace has $w=0$. Adding $N$ to $t_Q$
preserves every outer observation and increases $w$ by one. Thus an
outer trace alone cannot tell which sheet was used.

For compatible lifts and $1-b$ invertible modulo $Np$, use the common
center $c=a/(1-b)\\bmod Np$. Then $t_Q-c=b(t_R-c)\\bmod Np$. When
both centered ticks are units, the orbit number $I$ of note 129 obeys

$$
I(t_Q-c)-I(t_R-c)=I(b)\\pmod J.
$$

This follows by multiplication of cosets in the cyclic quotient generated
by 12. The relative increment is predictable from $b$. Reading the
individual classes requires the appropriate phase information.

## A controlled test on all four curves

Set $a=3$, $b=2$ and $c=-3$. For 32 inputs take $t_R=h^i$ from the
reference walk, $0\\le i<32$, and form $t_Q=3+2t_R$. This samples
different input pairs along the reference walk. It is distinct from
iterating $F$ on a single pair. Every input starts in class zero.

| Curve | Distinct uncentered output classes in the sample | Centered class change |
|---|---:|---:|
| secp160k1 | 20 of 30 | +3 |
| secp192k1 | 6 of 6 | +3 |
| secp224k1 | 16 of 18 | +2 |
| secp256k1 | 6 of 6 | +4 |

The uncentered counts are sample results. The centered difference is an
identity wherever the classes are defined. On secp256k1, three successive
doublings about the center return to the same class while multiplying
the displacement by eight.

Run `python3 -Werror -m notes.132_code.trace` to check the affine identities
separately from the controlled common-phase experiment.
