# Can local harmonics expose global winding?

[Two marks](139_two-marks.md) · [Translation spectrum](138_translated-harmonics.md) · [Checks](140_code/winding.py)

The goal is a coordinate computable from the signed point $P$, a public
generator $G$ and the curve parameters, with total time and space
polynomial in $\log N$, where $N$ is the prime order of $G$. We need to
distinguish two meanings of winding.

| Question | Test |
|---|---|
| Where is $P$ along the additive cycle? | Produce $K(O)=0$ and $K(P+G)-K(P)=1$ in $\mathbb Z/N$ for every $P$, including the wrap. |
| Which visit to $P$ occurred on the common cover? | Hold $P$ and the public frame fixed. Vary the actual lift. Show which measured input changes and how many visits it separates. |

The first law forces $K([k]G)=k\bmod N$ by induction. It also gives
$K(P+Q)=K(P)+K(Q)$ for any two points. A constant nonzero increment
can be normalized by subtracting the value at $O$ and dividing by the
increment. Even a perfect scalar coordinate only counts steps modulo $N$.

## Same point, different visit

A common tick $t$ has labels $(t\bmod N,t\bmod p)$. For a fixed outer
point $[k]G$ the full cover has $p$ possible ticks $k+Nw\bmod Np$.
The particular $H$ walk visits a subset. With $M$ its outer period,
compare steps $5$ and $5+M$ from tick 1.

| Observation | Result on all four named curves |
|---|---|
| Signed point and hence tangent line | Equal |
| Twelve modes from $G$ and $2G$ | Equal |
| Transported tangent vector and its coefficient | Different |
| Common angle computed from the supplied history | Different |

The coefficient scales a tangent vector along the same line. Computing
the canonical tangent afresh at $P$ erases this distinction. The angle
here is a control computed from the known step count. Supplying it to a
decoder would change the input.

Any deterministic trace started from the same $P$ with the same public
frame repeats exactly, even if it chooses the next mark based on earlier
readings. This excludes recovery of the historical visit from such a
trace at **any** cost. The outer scalar is already unique given $P$.
For that question the relevant gain is computational.

In fact the two rings and $P$ are equivalent up to a constant number of
field operations. Compute the rings by twelve additions, or recover $P$
by [interpolation](139_two-marks.md). At poles keep the identity flags
from the samples, and elsewhere the six-mode transform is invertible.
An efficient scalar conversion from either representation would therefore
give one from the other. This equivalence leaves open how to do it.

## Can several harmonics advance linearly together?

Allow arbitrary features $v(P)\in\mathbb F_p^m$, including nonlinear
combinations of the two rings. Suppose there are fixed $A,b$ over
$\mathbb F_p$ such that, at every point,

$$
v(P+G)=A v(P)+b.
$$

If any component varies, then
$\boxed{m\ge d=\operatorname{ord}_N(p)}$.

To see this, span the coordinate functions and the constant 1, then
quotient by the constants. Translation $T$ by $G$ preserves this space
of dimension at most $m$. Since $T^N=I$ and $p\ne N$, the polynomial
$X^N-1$ has distinct roots. Some eigenvalue on the quotient must differ
from 1. Otherwise $T$ is the identity there, so each coordinate changes
by a constant. Summing over $N$ steps forces each constant to vanish,
and translation is transitive.

As $N$ is prime, this eigenvalue has order $N$. Its Frobenius conjugates
are also eigenvalues and there are exactly $d$ of them. This proves the
bound. For a state containing the orientation mode $F_5$ as a linear
readout, with zero at exceptional sites, [note 138](138_translated-harmonics.md)
gives the stronger bound $h=\operatorname{lcm}(6,d)$. Each distinct
nonzero frequency present in the readout requires its own eigenspace.

| Curve | Any nonconstant state $d$ | State reading $F_5$ linearly $h$ |
|---|---:|---:|
| secp160k1 | $(N-1)/2$ | $N-1$ |
| secp192k1 | $(N-1)/2$ | $(N-1)/2$ |
| secp224k1 | $(N-1)/6$ | $N-1$ |
| secp256k1 | $(N-1)/6$ | $(N-1)/2$ |

### The wrap pinpoints the change of field

Imagine reading the canonical integer $0\le k<N$ directly in the
coordinate field, $R([k]G)=k\bmod p$. In cases with $N>p$ this is only
a residue. Its exact translation law is

$$
R(P+G)-R(P)-1=-N\,\mathbf 1_{\{P=-G\}}\quad\text{in }\mathbb F_p.
$$

The wrap leaves one nonzero impulse. If $R$ is an affine linear readout
of the state above, the span of its coordinates and 1 contains this
impulse and every translate of it. Those $N$ functions are independent,
so $m\ge N-1$. Over $\mathbb Z/N$ the impulse vanishes and a single
coordinate suffices once $k$ is available. Computing that change of
coordinates from the point remains open.

## Could a direct rational formula work?

Suppose a single ratio of polynomials in the twelve modes, each of total
degree at most $D$ over $\mathbb F_p$, agrees with $R$ except at $e$
points. Count all separate cases, including any undefined inputs, in $e$.

Each translated abscissa has one double pole, at the negative of its
mark. The twelve marks are distinct. All the modes are linear combinations
of these abscissas, so numerator and denominator have a common pole
bound of degree $24D$. Their ratio $f$ has pole degree at most $24D$
as well. Indeed, if the denominator has pole divisor $B$ and zero divisor
$Z$, its zeros add at most $\deg Z$ poles and its poles subtract
$\deg B$ from the common bound. These degrees are equal.

On at least $N-1-2e$ edges, $f(P+G)-f(P)-1$ vanishes. Its pole degree
is at most $48D$. It cannot vanish identically, since iterating the
identity $N$ times would give $N=0$ in $\mathbb F_p$. Counting zeros gives

$$
\boxed{48D\ \ge\ N-1-2e.}
$$

Allowing the identity and both six-point orbits as separate cases gives
$D\ge\lceil(N-27)/48\rceil$. For secp256k1 this **lower bound** has
251 bits. This concerns the degree after expansion. Repeated squaring
can produce an exponential degree with a linear number of operations.
The bound alone gives no superpolynomial running-time lower bound.

## Cost and decision

Count setup, stored constants, bit operations, peak memory and final
decoding. A table of size $N$, a scan of $(N-1)/6$ positions or an
explicit vector of that length exceeds the target as $N$ grows. For a
family with $d=\Omega(N)$ the linear state above is ruled out at
polylogarithmic width. The four rows are individual order computations.
They make no assumption about $d$ for other curves.

A candidate still worth testing would compute the additive coordinate
using a succinct nonlinear expression or a change of field. Require an
explicit evaluation cost and a proof of the increment across the wrap.
Known scalar labels, a supplied tick and a transported vector should each
be declared separately if used. Only the last two can distinguish lifts
when the outer scalar stays fixed.

Run `python3 -Werror -m notes.140_code.winding` from the repository
root. The checks verify the wrap on known edges and use the supplied factorizations in
[K1Phase](../draft/k1_phase.py) to compute orders and jump to two known
visits without scanning the orbit. These factors are inputs to the
experiment. No general cost bound for obtaining factorizations is assumed.
