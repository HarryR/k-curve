# Which motions differ only by calibration?

[Toolkit](../draft/motion_normal.py) · [Checks](176_code/normal.py) · [Arithmetic curvature](175_arithmetic-curvature.md)

Take the 97/79 pair and observe every 1248th multiplication by
$H=6+3ω$, starting at address 1. Let $a=H^{1248}$. Compare the walk
$x↦ax$ with the translation $x↦x+(a-1)$, chosen to match its first step.
In each row we move the starting point to zero and rescale the first
nonzero step to the smallest positive generator of its ideal.

| Level | Outer walk mod $97^h$ | Inner walk mod $79^h$ |
|---|---|---|
| 1 | stationary | stationary |
| 2 | $y↦y+97$ | $y↦y+79$ |
| 3 | $y↦8537y+97$ | $y↦2529y+79$ |

The translation keeps multiplier 1 at level three. The two walks now
differ in every allowed frame. The multiplier in the table describes
the walk on its visited addresses. Its highest digit is undetermined.

## What a calibration can change

Work on one side at a time in $R=ℤ/m^hℤ$, with $m=q$ outside and $m=p$
inside. Put $n=m^h$. Allow a single frame $y=ux+c$ with $u$ a unit,
fixed for the entire observation. The two local frames combine by CRT.
This allows all invertible scalar scales, including sign. Restricting
to Eisenstein units or requiring a fixed origin would give a finer
classification. We retain time zero, sampling interval and time order.

### The update on every start

Under this frame $x↦ax+b$ becomes $y↦ay+ub+(1-a)c$. The multiplier
survives unchanged. Put $g=\gcd(a-1,n)$. The offset modulo $g$ can
only be rescaled by a unit, so $\gcd(b,g)$ is invariant.

* If $g$ divides $b$, solve $(a-1)c=b$ with $u=1$. This moves one
  of the $g$ fixed points to zero and gives $y↦ay$.
* Otherwise let $t=\gcd(b,g)$. Then $b/t$ is a unit. Choosing
  $u=(b/t)^{-1}$ gives $y↦ay+t$. No origin eliminates this drift.

These constructions prove completeness. For example $Hx+1$ has local
multipliers 14 and 13 at level one. Shifting by 15 and 33 sends the
fixed points 82 and 46 to zero. Both multipliers differ from 1 by units,
so this centering works at every depth.

Changing the spatial sign reverses the offset and leaves $a$ alone.
Reversing time for a unit multiplier gives $a^{-1}x-a^{-1}b$.
The whole update is conjugate to its inverse exactly when $a^2=1$.
Necessity follows from invariance of $a$, and scaling by $-a$ suffices.

### One ordered walk

Put $v=(a-1)x_0+b$ and $d=\gcd(v,n)$. If $d=n$ the walk is stationary.
Otherwise choose $y=u(x-x_0)$ with $u=(v/d)^{-1}$. The increments become
$d,ad,a^2d,\ldots$. Every visited address is divisible by $d$, so the
canonical update on this walk is

$$y_0=0,\qquad y_{i+1}=A y_i+d,\qquad A=a\bmod(n/d).$$

The first two increments determine $d$ and $A$ uniquely. Divide both
increments by $d$ and take their ratio modulo $n/d$. This proves that
three consecutive observations beginning at time zero suffice under
the assumed affine recurrence. Even the complete walk cannot distinguish
multipliers differing by a multiple of $n/d$ with the same first step.
For stationary walks the toolkit uses the representative $(0,0)$.

Both classifications give $1+m+\cdots+m^h$ classes. For walks, count
one stationary case and $n/d$ multipliers for each proper divisor $d$.
For maps, count one centered case per multiplier and one drift case per
$j<h$ for each $a≡1\pmod{m^{j+1}}$, with drift $m^j$.

## First distinguishing depth

For two exact commands and starts, let $s,t$ be local valuations of
their first steps and $a,a'$ their multipliers. Use the prime $ρ=π-1$
outside and $π$ inside, with valuation of zero infinite.

* If $s≠t$, one walk starts moving first at level $1+\min(s,t)$.
* If both steps vanish exactly, they remain equivalent forever.
* For $s=t<∞$, the first separation is $1+s+ν(a-a')$, since level
  $h>s$ retains exactly $h-s$ digits of the multiplier.

For $L=π(π-1)$ compare $(1+L)x$ and $x+L$. At start 1 the addresses
agree modulo $L^2$ for all times by the binomial expansion. At time two
their difference is $L^2$. Both first steps equal $L$, so separation
survives recalibration at level three on both sides. At start zero the
first walk stays fixed and the second moves at level two. Thus a second
controlled start can replace one extra lift in this experiment.

## What survives lifting?

Addition and multiplication exist at every scalar level. Reduction
preserves both. What fails is choosing one representative of each
lower value while preserving the operations.

* No additive section from level $h$ to $h+1$ exists. Every lift of 1
  has additive order $m^{h+1}$, while 1 below has order $m^h$.
* From the residue field, the Teichmüller choice $x^{m^{h-1}}\bmod m^h$
  preserves products at any target depth $h$, including zero.
* From level $h≥2$ even a multiplicative section on all units fails.
  Every lift $1+m+k m^h$ of $1+m$ has order $m^h$ upstairs versus
  $m^{h-1}$ downstairs. For odd $m$, expanding $(1+m^r u)^m$ with
  $r≥1$ and $u$ a unit raises the valuation of the difference from 1
  by exactly one. Iterating proves both orders.

The roots of unity still lift multiplicatively throughout. The new
digits record carries and principal units. This obstruction concerns
scalar reduction. The prime-to-characteristic torsion lift of curve
points is a separate construction.

## Reproduction and scope

Run `python3 -Werror -m notes.176_code.normal`. Compare the two local
`.key` values returned by `motion_normal`, supplying `start` only for a
walk. For equal keys, `.frame_to` gives a witnessing scale and shift.
`walk_separation` takes two exact triples (multiplier, offset, start).

The checks exhaust moduli 7, 13 and 49, exercise actual paired jets
through level two on 13/7 and 97/79, and compare scalar forms through
level four on both examples and four named k1 curves. Higher levels
here are scalar computations. At fixed depth the modular arithmetic
cost is polynomial in the prime bit length for bounded-size commands.
Exact valuation costs also depend on the size of the supplied commands.
These results assume known addresses or observed scalar increments.
They do not recover an unknown scalar from an affine endpoint.
