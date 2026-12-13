"""Coordinate transfers on small marked covers. See note 126 for the indexing cost."""
from __future__ import annotations

from dataclasses import dataclass

from .base import Point
from .cover import EisensteinCover
from .curve import Curve
from .eisenstein import Eis, UNITS, ZERO
from .motion import Endpoint, _point


@dataclass(frozen=True)
class PointTransfer:
    """Target point, shared lift and shift for the reverse transfer."""

    point: Point
    address: Eis
    return_shift: Eis


class _OrbitIndex:
    """One oriented address per orbit. The common omega acts conjugately on F."""

    def __init__(self, curve: Curve, mark: Point, period: Eis, conjugate: bool):
        self.curve = curve
        self.period = period
        self.rotation = pow(curve.beta, 2 if conjugate else 1, curve.p)
        self.rows: dict[int, tuple[Point, Eis]] = {}
        # Explore the six-neighbour quotient from O. A representative suffices:
        # rotating a vertex permutes the six directions of its neighbours.
        steps = list(self._rotations(mark))
        pending = [(None, ZERO)]
        while pending:
            P, z = pending.pop()
            for step, unit in steps:
                Q = curve.add(P, step)
                if Q is None:
                    continue
                key = pow(Q[0], 3, curve.p)
                if key not in self.rows:
                    row = Q, (z+unit) % period
                    self.rows[key] = row
                    pending.append(row)
        if 6*len(self.rows)+1 != curve.order:
            raise ValueError("mark or curve is incompatible with the six-point orbits")

    def _rotations(self, point: Point):
        x, y = point
        for i, unit in enumerate(UNITS):
            yield (x, y if i < 3 else -y % self.curve.p), unit
            x = x*self.rotation % self.curve.p

    def locate(self, point: Endpoint) -> Eis:
        P = _point(self.curve, point)
        if P is None:
            return ZERO
        rep, z = self.rows[pow(P[0], 3, self.curve.p)]
        for Q, unit in self._rotations(rep):
            if Q == P:
                return unit*z
        raise ValueError("point does not belong to the indexed orbit")


class CoverPointMap:
    """Nearest transfers for a marked EisensteinCover, with optional sheet shifts.

    Construction visits both component grids, never the product. This is a
    small-curve index, not a scalable inversion of the marked point map.
    Outer denotes the rho side and inner the pi side, as in note 125.
    """

    def __init__(self, cover: EisensteinCover, *, max_sites: int = 200_000):
        E, F = cover.pair.curve, cover.pair.companion
        if E.order + F.order > max_sites:
            raise ValueError("building the point index would exceed max_sites")
        self.cover = cover
        self._outer = _OrbitIndex(E, cover.marks[0], cover.rho, False)
        self._inner = _OrbitIndex(F, cover.marks[1], cover.pi, True)

    @property
    def orbit_counts(self) -> tuple[int, int]:
        """Stored nonidentity representatives on the outer and inner curves."""
        return len(self._outer.rows), len(self._inner.rows)

    def to_inner(self, point: Endpoint, *, shift: Eis = ZERO) -> PointTransfer:
        """Transfer an outer point. A shift selects another lift of the source."""
        z = self._outer.locate(point) + self.cover.rho*shift
        return PointTransfer(self.cover.points(z)[1], z, z.round_div(self.cover.pi))

    def to_outer(self, point: Endpoint, *, shift: Eis = ZERO) -> PointTransfer:
        """Transfer an inner point, optionally with a saved return_shift."""
        z = self._inner.locate(point) + self.cover.pi*shift
        return PointTransfer(self.cover.points(z)[0], z, z.round_div(self.cover.rho))

    def outer_preimages(self, point: Endpoint) -> tuple[Point, ...]:
        """Every outer point whose default to_inner transfer lands here."""
        v = self._inner.locate(point)
        lifts = (v+self.cover.pi*u for u in (ZERO, *UNITS))
        return tuple(self.cover.points(z)[0] for z in lifts if z % self.cover.rho == z)

    def inner_preimages(self, point: Endpoint) -> tuple[Point, ...]:
        """Every inner point whose default to_outer transfer lands here."""
        r = self._outer.locate(point)
        lifts = (r+self.cover.rho*u for u in (ZERO, *UNITS))
        return tuple(self.cover.points(z)[1] for z in lifts if z % self.cover.pi == z)

    def join(self, outer: Endpoint, inner: Endpoint) -> Eis:
        """Place two supplied points together on the common torus."""
        r, v = self._outer.locate(outer), self._inner.locate(inner)
        return (self.cover.pi*r-self.cover.rho*v) % self.cover.period
