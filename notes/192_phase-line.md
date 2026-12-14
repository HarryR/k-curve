# Which layers share a straight line?

[Toolkit](../draft/phase_line.py) · [Checks](192_code/line.py) ·
[Address tori](117_difference-torus.md) · [Common tick](141_common-scalars.md) ·
[Pairing coordinates](27_symplectic-navigator.md)

Take marked point groups of distinct prime orders $q$ outside and $p$
inside. Their coordinate fields have sizes $p$ and $q$ respectively.
Set $M=pq$. The two orders share a marked tick. A uniform choice of
tick modulo $M$ visits every pair once.

## A straight line on a flat torus

With supplied tick $t$, use turns $θ=t/M$, $x=t/q$, $y=t/p$ modulo 1.
The continuous line and its transverse coordinate are

$$ (x,y)=(pθ,qθ)\pmod 1,\qquad ν=py-qx\pmod 1. $$

The integer direction $(p,q)$ is primitive and $(-q,p)$ is its
Euclidean normal in the unit square. Choose $ap+bq=1$. The rows
$(a,b)$ and $(-q,p)$ have determinant one. They give exact coordinates

$$θ=ax+by,\quad ν=-qx+py,\qquad x=pθ-bν,\quad y=qθ+aν.$$

Changing the Bézout solution changes the first reading by a multiple
of the second, so the phase on the line is independent of this choice.
The first row generally is not a metric tangent. It gives a single-valued
phase on the wrapped line, which ordinary orthogonal projection need
not do.

For concentric circular clocks with lengths per turn proportional to
$q,p$, the two arcs traversed in one tick have equal length. Thus the
radius ratio for equal travel per tick is $q:p$, fixed up to common
scale. In physical coordinates the direction is then diagonal. The
angular normal above is a covector, with the metric normal depending
on the chosen radii. These are two clocks on a flat product, distinct
from the two-dimensional Eisenstein address lattices of note 117.
No preferred embedding of the finite groups into Euclidean space is
implied.

## Which operations follow the same line?

* Addition advances the common tick. Its group has order $M$.
* A unit $u$ modulo $M$ sends $t$ to $ut$. These actions form
  $C_{q-1}×C_{p-1}$, of order $(q-1)(p-1)$ and exponent
  $\operatorname{lcm}(q-1,p-1)$. They act on the line. They are
  generally not another copy of its additive circle.
* The units congruent to 1 modulo $M$ inside the ring modulo $M^2$
  do give an exact copy. Write $J(t)=1+Mt$. Then
  $J(t)J(s)=J(t+s)\bmod M^2$ and $J(t)^u=J(ut)$. This is a
  particular subgroup, not the full unit group or its Cartesian
  square. Its construction requires a tick.
* On each curve choose a pairing argument giving a nontrivial
  character on the marked line. For the alternating pairing this
  requires an independent torsion direction. With roots defined by
  evaluating at the marks, the two readings are $(ζ_q^t,ζ_p^t)$.
  Addition becomes multiplication and unit action becomes powering.
  These roots live in different extension fields. The product here
  is an ordered pair, not a field product.

A change of dual direction by a nonzero factor raises both its root
and its readings to the same power. The relative exponent stays fixed.
To draw the readings on circles we choose abstract identifications
$ζ_q↦\exp(2πi/q)$ and $ζ_p↦\exp(2πi/p)$. These assignments specify
the drawing for known powers. Pairing evaluation alone does not output
their numerical angles. An embedding degree is the required extension
degree, not a scale for the angle. In this setting it is the order of
the field size modulo the point order.

## Why the normal cannot select a historical visit

For $q=97,p=79$, the transverse coordinate is $79y-97x$ and a phase
is $-27x+22y$. Since $-27·79+22·97=1$ the inverse is exact.

| Tick | Outer turns | Inner turns | Transverse reading |
|---|---|---|---|
| 1 | 1/97 | 1/79 | 0 |
| 98 | 1/97 | 19/79 | 0 |

For any grid pair $(i/q,j/p)$ the normal reads $j-i=0\bmod1$.
Every pair passes because the single continuous curve winds through
every grid site. Observing just one outer point leaves $p$ choices.
The paired values separate these visits once both are supplied.
ECDSA or Schnorr verification relations give constraints on their
specified points. A second observed phase or a recorded trajectory
needs its own source.

Run `python3 -Werror -m notes.192_code.line`. The script tests the
rational turns and principal units for every tick and checks selected
actual pairing values in degrees 16 and 13. It uses the toolkit's
alternating ratio of reduced Tate pairings and the reduced Tate
pairing separately, without a discrete-log table. This tests the
character laws used here, without identifying the exact normalization
of the alternating ratio with a particular Weil pairing convention.
No pairing-friendly family or large extension is needed for this test.
