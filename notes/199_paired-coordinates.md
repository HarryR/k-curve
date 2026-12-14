# Which coordinates identify a paired doubling step?

[Checks](199_code/coordinates.py) · [Sixfold tour](190_sextic-tour.md) ·
[Closed frames](197_closed-frames.md) · [One walk, four windings](198_geodesic.md)

On the marked 97/79 doubling walk, **the outer y and inner x together
identify the step modulo 624**. The two y coordinates identify exactly
the 208 positions of the shared rotation quotient. Both results use
ordinary affine coordinates. No tangent calibration is required.

## From a single orbit to a pair

Let $P_n=[2^n] (50,5)$ over the field of 79 elements and
$Q_n=[2^n] (1,43)$ over the field of 97 elements. Their periods are
48 and 39. We assume the marks and synchronized start are fixed.

On either curve, the readings below identify orbits of a subgroup of
the six CM units. Equal x allows negation, equal y allows the three
cube roots of unity acting on x, and equal $r=y^2/x^3$ allows both
because $r=1+b/x^3$. All points visited have nonzero x and y.

If the doubling period is $L$ and the subgroup size is $h$, the reading
has exact period $d=L/\gcd(L,h)$. Indeed, in the cyclic multiplicative
group of the prime scalar field, the powers of two meet that subgroup
in exactly $\gcd(L,h)$ elements. Two steps give the same reading
precisely when their difference is divisible by $d$. This extends the
[argument for the sextic quotient](190_sextic-tour.md) to each coordinate.

For two readings, both divisibility conditions must hold. Taking the
least common multiple gives the number of distinct pairs in one lap.
The margins show the individual periods.

| Outer / inner | Signed (39) | x (39) | y (13) | r (13) |
|---|---:|---:|---:|---:|
| Signed (48) | 624 | 624 | 624 | 624 |
| x (24) | 312 | 312 | 312 | 312 |
| y (16) | 624 | **624** | **208** | 208 |
| r (8) | 312 | 312 | 104 | **104** |

For example, steps 0 and 312 have identical x readings. The outer point
changes from $(50,5)$ to $(50,74)$ and the inner mark returns. Even a
signed inner point leaves this ambiguity. On the inner orbit negation
never occurs as a power of two because 39 is odd.

The two y readings agree exactly at separations divisible by 208.
By [note 197](197_closed-frames.md), a jump of 208 acts by the same
CM rotation on both points. Thus these readings realize the viewer's
three-sheet quotient directly. Independently forgetting all six units
on each side merges a further pair of positions, 104 steps apart.

## Reading the step on the toy walk

Store the first 16 outer y readings and the first 39 inner x readings,
each keyed by value with its zero-based position. For a synchronized
sample look up $i=n\bmod16$ and $j=n\bmod39$. Then

$$n=273i+352j\pmod{624}.$$

The coefficients reduce to $(1,0)$ and $(0,1)$ modulo $(16,39)$.
Every combination occurs once, so these readings alone cannot detect
a mismatched pair of samples. For example, $(5,35)$ gives $i=0$ and
$j=13$, hence step 208. The two small tables use 55 entries in total.

Run `python3 -Werror -m notes.199_code.coordinates` to enumerate both
orbits by addition, verify all 16 combinations and decode every step.

## What the toolkit supplies

- [ConicFrame](../draft/conic_frame.py) recovers a signed point from
  two readings on **one** curve. Here the known relation between two
  walks lets us use one coordinate from **each** curve.
- [SexticTour](../draft/sextic_tour.py) splits a supplied step count.
  [PhaseLine](../draft/phase_line.py) works with coprime orders. The
  original periods 48 and 39 share a factor of three. Reducing the outer
  observation to y gives coprime periods 16 and 39.
- The decoded exponent specifies $2^n$ modulo $97·79$ on this orbit.
  A signed outer point alone repeats 13 times with distinct companions.
  No deterministic function of that point can select the historical visit.
  [CoverPointMap](../draft/cover_map.py) selects a geometric partner by
  convention and still needs point location for a fresh affine input.

The tables cost linear work in the individual observation periods.
The proof of injectivity gives no fast way to invert those readings at
large periods. The [additive index test](140_global-winding.md) also
asks for every point, including points outside the doubling orbit.
