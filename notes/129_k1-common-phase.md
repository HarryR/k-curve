# Common phase and motion orbits on the k1 curves

[Toolkit](../draft/k1_phase.py) · [Checks](129_code/phase.py) ·
[Signed angle](118_one-relative-phase.md) · [Two clocks](109_torus-visits.md)

Use the four named k1 curves directly, with their own equations, orders,
orientations and generators. Write $N$ for the outer group order and $p$
for the field size. The companion has order $p$. The choice of its
nonzero mark sets the unit for the inner label.

The [seeded example](128_seeded-construction.md) imposes outer doubling
after two steps. That condition is unsuitable here. For the fixed
$H=6+3\\omega$ we have $H^2=27(1+\\omega)$, a dilation and a unit rotation.
The norm of $H^2-2$ is 679, so none of these outer periods divide it.

## An integer coordinate for the whole cover

Write $\\rho=\\pi-1$, $L=\\rho\\pi$ and $C=Np$. Use an integer tick $t$
modulo $C$ for simultaneous translation by the two marks. The two labels
are $k=t\\bmod N$ and $a=t\\bmod p$. The Chinese remainder theorem gives

$$
 t=a+p(p^{-1}\\bmod N)(k-a)\\pmod C.
$$

The corresponding centered address is $t\\bmod L$. For
$\\bar L=A+B\\omega$, the first angular reading in turns is
$(At\\bmod C)/C$. Since $C$ is squarefree, $A$ is a unit modulo $C$.
An exact reading in ticks therefore converts back by multiplication by
$A^{-1}$. This implements [note 118](118_one-relative-phase.md) with integers.

Let $h$ combine $6+3\\lambda\\bmod N$ and $6+3\\beta\\bmod p$ by the
same formula. A motion step multiplies by $h$. A simultaneous unit
translation adds one. A sequence of these motions acts as
$t\\mapsto mt+c\\pmod C$, with composition
$(m,c)\\circ(n,d)=(mn,md+c)$. The whole grid has $C$ sites. The period
$D$ of multiplication by $h$ on an invertible tick measures elapsed steps.

```python
from draft import K1Phase

q = K1Phase("secp256k1")
t = q.advance(1, 10**100 + 7)
assert q.from_angle(q.angle(t)) == t
assert q.tick(q.address(t)) == t
assert q.advance(t, -(10**100 + 7)) == 1
assert q.orbit(t) == 0
assert q.orbit(2*t) == 4
assert q.orbit(-t) == 3
```

## How many visits, and how many orbits?

Let $M,T$ be the multiplicative orders of the outer and inner multipliers
and $g=\\gcd(M,T)$. Define $u=(N-1)/M$ and $v=(p-1)/T$. Each motion
orbit with both labels nonzero has period $D=MT/g$ and visits each
of its outer points $T/g$ times. The number of such orbits is

$$
 J=\\frac{(N-1)(p-1)}D=uvg.
$$

The table uses the toolkit roots throughout. The conjugate step is
$\\bar H=3-3\\omega$. The last column is the increment under simultaneous
doubling in the orbit numbering below.

| Curve | Step | $u$ | $v$ | $g$ | Visits per visited point | $J$ | Doubling |
|---|---|---:|---:|---:|---|---:|---:|
| secp160k1 | $H$ | 2 | 5 | 3 | $(p-1)/15$ | 30 | +3 |
| secp160k1 | $\\bar H$ | 1 | 10 | 3 | $(p-1)/30$ | 30 | +3 |
| secp192k1 | $H$ | 1 | 1 | 6 | $(p-1)/6$ | 6 | +3 |
| secp192k1 | $\\bar H$ | 1 | 2 | 3 | $(p-1)/6$ | 6 | 0 |
| secp224k1 | $H$ | 2 | 3 | 3 | $(p-1)/9$ | 18 | +2 |
| secp224k1 | $\\bar H$ | 1 | 3 | 6 | $(p-1)/18$ | 18 | +11 |
| secp256k1 | $H$ | 1 | 2 | 3 | $(p-1)/6$ | 6 | +4 |
| secp256k1 | $\\bar H$ | 1 | 1 | 6 | $(p-1)/6$ | 6 | +4 |

For $u=2$ the chosen walk visits only half the nonzero outer points.
Zero components remain zero under either multiplier. The two axes and
the origin are excluded from $J$, but integer phase arithmetic includes them.

## Read the orbit without finding the time

For these eight cases, multiplication by **12** cycles through all $J$
orbits. This is a verified choice of generator for the quotient. Its
meaning depends on the curve and the step. Each invertible tick has a
unique expression

$$
 t=12^i h^j\\pmod C,\\qquad 0\\le i<J,\\quad 0\\le j<D.
$$

To read $i$, take two small-order residues

$$
 S(t)=(k^{M/g}\\bmod N,\\ a^{T/g}\\bmod p).
$$

This homomorphism has image of size $(ug)(vg)=Jg$. The image of $h$
has order $g$. Its preimage subgroup $S^{-1}(\\langle S(h)\\rangle)$
has size $D$ and contains $\\langle h\\rangle$, so the two coincide.
Consequently the signatures $S(12^i h^r)$ for $0\\le r<g$ identify
exactly one orbit. The constructor checks all $Jg$ signatures for
distinctness, at most 108 entries here. This also verifies the choice
of 12. A query takes two modular powers and a lookup. No orbit walk or
point index is involved. This classification leaves $j$ within the orbit
unresolved.

## The six classes on secp256k1

Use the toolkit's cubic roots $\\lambda,\\beta$ to define two readings
$x,y\\in\\{0,1,2\\}$ on the **labels** by

$$
 k^{(N-1)/3}=\\lambda^x\\pmod N,\\qquad
 a^{(p-1)/3}=\\beta^y\\pmod p.
$$

Let $b$ be zero for an inner square and one for an inner nonsquare.
For $H$, the orbit number satisfies

$$
 \\boxed{i\\equiv y-x\\pmod3,\\qquad i\\equiv b\\pmod2.}
$$

Indeed $H$ gives $(x,y,b)=(2,2,0)$ and 12 gives $(1,2,1)$.
These readings are additive under multiplication. For $\\bar H$ keep
the cubic difference and XOR $b$ with the outer nonsquare bit.
The experiment checks the formulas on the full signature image.

Thus the orbit starting at the two marks consists exactly of pairs with
an inner square and matching cubic readings for $H$. For each fixed
nonzero $k$, the admissible inner labels form one coset of the sixth
powers in the field. This explains the $(p-1)/6$ choices directly.
Doubling adds 4 modulo 6, so it cycles $0,4,2$ and $3,1,5$. Negation
adds 3. The CM rotation by $\\omega$ preserves the class.
The sign here is a quadratic character. It need not agree with the
half of a geometric circle occupied by a point.

## What can be done on an affine input?

Keep a tick in the form $([k]R,a)$. Multiplication by any **known**
integer $m$ works directly as $([m]P,ma\\bmod p)$, including conversion
to and from the first angular coordinate. This representation preserves
addition. Its first component stays a curve point.

```python
P = q.curve.generator().xy()
state = (P, 1)
encoded = q.scale_state(q.angle(1), *state)
assert q.scale_state(q.from_angle(1), *encoded) == state
assert q.scale_state(q.multiplier, *state)[0] == q.walk.at(1).point
```

A supplied inner coefficient can be propagated this way for arbitrary
$P$. Choosing a coefficient defines a lift. It does not identify which
visit produced $P$. Reading the integer tick or the outer cubic character
from $P$ alone is a separate problem. In particular, substituting an
affine coordinate for $k$ in the signature has no justification here.

Run `python3 -Werror -m notes.129_code.phase` to verify the order
factorizations, signatures, angle conversions and agreement with both
affine projections. The geometric cross-check picks a companion model
and mark separately. The phase calculation uses only the named curve
and public factor data.
