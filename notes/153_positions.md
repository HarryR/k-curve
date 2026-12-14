# The 32 positions and their signed double cover

[Experiment](153_code/positions.py) · [Matched curves](152_rotation-invariants.md) ·
[Two doubling orbits](105_doubling-orbits.md) · [Oriented readings](106_retained-geometry.md)

## What is one position?

Use the order conditions of note 152, including secp256k1 in the toolkit
orientation. Write $q-1=192R$ with $\gcd(R,6)=1$. The shifts of
$\tau=1-\phi,\ \phi,\ [2],\ -1$ in the 192-phase coordinate are
$43,64,128,96$. Hence the six unit choices generate exactly the
multiples of 32. Forgetting them leaves 32 positions. We number them
in **order of travel by $\tau$**. One step adds 11 in the old $H$
index modulo 32, so three such steps advance one old slot.

More directly, $2$ has order $3R$ modulo $q$. Its subgroup contains
$\lambda$ and excludes $-1$. Consequently each of the 32 positions
is precisely one orbit of **signed doubling** $P\mapsto\pm[2]P$,
of size $6R$. On $x$ this becomes one cycle of length $3R$.
On the sixfold projection
$$
c(P)=1-3b/y(P)^2
$$
it becomes one cycle of length $R$. Equality of $c$ fixes $y^2$ and
$x^3$, hence identifies exactly the six units. All affine points here
have nonzero $x,y$ since the groups have prime order greater than 3.

## Remove the drift without finding its logarithm

Set $U=2\phi$, a generator of the order-$R$ subgroup. Write $t=1-\lambda$
and calculate in the outer scalar field
$$
e=R(R^{-1}\bmod192),\qquad a=t^e,\qquad v=t^{1-e},\qquad w=\lambda^2a.
$$
Use $W=[w]$ for the corresponding action. Since $e$ is 1 modulo 192
and 0 modulo $R$, the two factors have orders 192 and $R$ respectively.
The exact split on the signed point is
$$
\boxed{\tau=\phi W[v],\qquad W^{32}=-1,\qquad W^{64}=1.}
$$
Indeed $a^{32}=-\lambda^2$ by the phase shift 43 and the absence of
an order-$R$ component. Multiplying $a$ by $\lambda^2$ cancels that
cubic rotation after 32 steps. The sign survives. This is a scalar
identity on the rational group, not an equality of algebraic
endomorphisms on every extension.

There is no way to remove this final sign with a fixed lift of the
same one-step move. In the cyclic 192-phase group the six possible
shifts are $43+32j$. They are all odd, so none has order dividing 32.
Only two give order 64, namely the shifts divisible by three. Our
choice is 171. Equivalently the 192 phases split as $64\times3$,
with the sign inside the 64-cycle. Treating them as 32 independent
positions with six labels works as a set but loses the wrap rule.

## An exact rectangular grid

Define
$$
C_{i,j}=c(W^i[2^j]G),\qquad (i,j)\in\mathbb Z/32\times\mathbb Z/R.
$$
These are all the projected points, once each. Doubling moves along
a row and $W$ moves down a column. Since $v$ is a power $U^s$,
the original $\tau$ acts diagonally by $(i,j)\mapsto(i+1,j+s)$.
Only the small experiments determine $s$ by enumeration. Computing
$W$ itself takes a modular power and ordinary point multiplication.

| Order $q$ | $R$ | $w$ | $s$ | Drift after 32 ordinary $\tau$ steps |
|---:|---:|---:|---:|---:|
| 2096449 | 10919 | 814629 | 3430 | 570 |
| 2527297 | 13163 | 415625 | 8055 | 7663 |

The script checks every cell against an independently started $\tau$
row. On the first example, starting at $G$, 32 ordinary steps arrive
at the projection of $[2^{570}]G$. The corrected steps arrive at
$-G$ itself. After 64 corrected steps the signed point returns.

## Which direction carries the position?

The row sum $\sum_j C_{i,j}$ identifies all 32 positions on both
examples. So does the oriented area from note 105,
$$
\sum_j(C_{i,j}C_{i+1,j+1}-C_{i,j+1}C_{i+1,j}),
$$
with cyclic indices. Pairing the rows at the original offset $s$
also yields 32 distinct areas on each example. These are measured
separations, not guaranteed for other curves. All cost $O(R)$ directly.

A column is much shorter. For a primitive 32nd root $\zeta$ define
$$
Z_f(P)=\sum_{i=0}^{31}\zeta^{-fi} c(W^iP).
$$
The root fits in $\mathbb F_{p^2}$ on all three curves.
For odd $f$, $Z_f(WP)=\zeta^f Z_f(P)$ rotates through 32 steps
whenever the reading is nonzero. The missing condition is
$Z_f(2P)=Z_f(P)$. For $f=1$, across the doubling row of $G$,
all 10919 values in the first experiment and all 13163 in the
second were different and nonzero. A short column gives a rotation
with a different calibration on each column.

For every odd $f$ on both controls there was a $j\le6$ for which
$Z_f([2^j]G)/Z_f(G)$ was a nonsquare in $\mathbb F_{p^2}$. Its
order therefore contains the full power of two in $p^2-1$, including
32. Any fixed integer exponent making the reading invariant along
that row must be divisible by 32 and so kills its rotation under $W$.
This excludes that particular correction even with a fixed nonzero
normalization. It does not address joint readings or nonlinear
combinations of several frequencies.

Summing the short reading over the doubling row restores invariance
and gives a nonzero rotating mode at frequency one on both examples.
This costs $32R$ directly. The short action is efficient. Locating
a supplied point in the common row frame remains open.

Run `python3 -Werror -m notes.153_code.positions`. On secp256k1
the checks cover orders and the exact multiplier split only.
