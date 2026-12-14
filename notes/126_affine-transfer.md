# From affine coordinates to a point on the other curve

[Point map](../draft/cover_map.py) · [Command and tests](126_code/transfer.py) ·
[Constructing the cover](123_inside-out.md)

Given the common period, curve models and marks, take a point on either
curve and choose the nearest sample on the other in the normalized
hexagonal metric. This is the convention of [note 117](117_difference-torus.md).
A returned shift makes the transfer exactly reversible. The caller
does not need the point's scalar label.

## Try either direction

For the example $L=47-54\omega$, $R=(50,5)$ and $S=(1,43)$, run

```sh
python3 -m notes.126_code.transfer --outer 25 67
python3 -m notes.126_code.transfer --inner 82 92
python3 -m notes.126_code.transfer --inner 82 92 --shift 1 1
```

The two shift arguments are the coefficients of $1,\omega$.
For another pair or different marks, construct the index in Python.

```python
from draft import CoverPointMap, Eis, EisensteinCover

cover = EisensteinCover(Eis(47, -54), marks=((50, 5), (1, 43)))
mapping = CoverPointMap(cover)
hit = mapping.to_inner((25, 67))
assert hit.address == Eis(-5, -5)
assert hit.point == (82, 92)
assert hit.return_shift == Eis(1, 1)
assert mapping.to_outer(hit.point, shift=hit.return_shift).point == (25, 67)
assert set(mapping.outer_preimages(hit.point)) == {(41, 6), (25, 67)}
```

The outer side always means the $\rho$ component in this API and the
inner side means the $\Pi$ component, even for a reversed pair. Use
`None` for a curve identity. A coordinate tuple is checked against
the chosen input curve.

## How the marked frame is built

Starting at the origin with address zero, add the six unit directions
of the mark. Each time an unseen orbit is reached, store a representative
point together with the address reduced modulo that curve's period.
Expand each orbit just once. Rotation permutes the set of six directions,
so visiting only the representative reaches all neighbouring orbits.
The unit step alone generates the group, ensuring coverage.

The key $x^3$ selects an orbit. Comparing the two coordinates with
the six signed rotations of its representative selects the correct
orientation. On the inner side $\omega$ acts via $\phi_F^2$, as in
[note 110](110_companion-curves.md). The identity is handled separately.
This constructs the index from the inside out using only the marks
and local addition. It retains 16 outer and 13 inner representatives.

## Adjustment and exact return

Let $A$ be the source period and $B$ the target period. Locate the
source point at its centered address $r$. For a chosen shift $u$ use

$$
z=r+A u,\qquad v=z\bmod B,\qquad b=(z-v)/B.
$$

Adding $Au$ preserves the source point. The default $u=0$ minimizes
the difference phase since $r$ is shortest among all source lifts.
Project $z$ to the target curve and return $b$. The target's index
recovers $v$ from the affine coordinates, so adding $Bb$ reconstructs
the exact same lift $z$. No rounding of numerical angles is involved.

For $(25,67)$ we get $r=-5-5\omega$. The inner point $(82,92)$ has
centered address $v=5+2\omega$. Their difference is
$\Pi(1+\omega)$. Reverse transfer with no shift uses $v$ and returns
$(41,6)$. Using $1+\omega$ instead restores $(25,67)$. These are the
two branches in [note 125](125_addition-through-the-cover.md).

A different lift can preserve a particular visit. For example,
`mapping.to_inner((25, 67), shift=Eis(-1, -1))` uses $6+3\omega$
and returns $(27,26)$. If both endpoints are already known,
`mapping.join((25, 67), (27, 26))` recovers the same common address
by combining the two indexed residues. Use `cover.split(hit.address)`
to carry a transfer into the common addition law.

## Scope and checks

[Note 127](127_transfer-without-an-index.md) adds an unindexed mode
and direct transfers of retained addresses. The single-point commands
use that mode. The following costs describe the default indexed class.

The index is tied to its marks. Its construction uses $O(N+p)$ point
and lattice operations, storing $(N-1)/6+(p-1)/6$ representatives.
It is a precomputed inversion of the marked point coordinates for small
curves. It does not give a polylogarithmic method to locate an arbitrary
point. The default setup budget is 200,000 combined sites. A query uses
an orbit lookup, up to six orientation comparisons, lattice arithmetic
and the existing forward point projection. If an address is already
retained from a walk, `cover.points(z)` needs no index.

Running `python3 -Werror -m notes.126_code.transfer` checks both directions,
including all 176 round trips on the main two grids. It verifies all
7,663 paired addresses and independently minimizes the exact distance
for each source in both directions. It also tests different marks, the
reversed pair, the 13 by 7 cover and the 673 by 661 grids.
