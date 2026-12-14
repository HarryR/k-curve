"""Nearest transfers on marked covers. See notes 126 and 127 for the two modes."""
from __future__ import annotations

from math import isqrt

from .base import Point
from .cover import EisensteinCover, PointTransfer
from .curve import Curve
from .eisenstein import Eis, UNITS, ZERO
from .motion import Endpoint, _point


class _Grid:
    """One marked component. The common omega acts conjugately on F."""

    def __init__(self, curve: Curve, mark: Point, period: Eis, conjugate: bool, indexed: bool):
        self.curve = curve
        self.mark = mark
        self.period = period
        self.rotation = pow(curve.beta, 2 if conjugate else 1, curve.p)
        self.rows: dict[int, tuple[Point, Eis]] = {}
        if not indexed:
            return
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

    def _scan(self, key: int) -> tuple[Point, Eis]:
        """Visit one sector of successive hexagonal rings with constant storage."""
        E = self.curve
        x, y = self.mark
        step = (x*self.rotation % E.p, y)
        start = None
        for d in range(1, isqrt(4*E.order)//3 + 1):
            start = E.add(start, self.mark)
            Q = start
            for j in range(d):
                if Q is not None and pow(Q[0], 3, E.p) == key:
                    return Q, Eis(d, j) % self.period
                if j+1 < d:
                    Q = E.add(Q, step)
        raise ValueError("point not found in the marked grid")

    def locate(self, point: Endpoint | Eis) -> Eis:
        if isinstance(point, Eis):
            return point % self.period
        P = _point(self.curve, point)
        if P is None:
            return ZERO
        key = pow(P[0], 3, self.curve.p)
        rep, z = self.rows[key] if self.rows else self._scan(key)
        for Q, unit in self._rotations(rep):
            if Q == P:
                return unit*z
        raise ValueError("point does not belong to the indexed orbit")


class CoverPointMap:
    """Nearest transfers for a marked EisensteinCover, with optional sheet shifts.

    By default construction visits both component grids, never the product.
    With indexed=False an affine query scans its source grid on demand.
    An Eisenstein address always bypasses the point lookup.
    Outer denotes the rho side and inner the pi side, as in note 125.
    """

    def __init__(self, cover: EisensteinCover, *, indexed: bool = True,
                 max_sites: int = 200_000):
        E, F = cover.pair.curve, cover.pair.companion
        if indexed and E.order + F.order > max_sites:
            raise ValueError("building the point index would exceed max_sites")
        self.cover = cover
        self._outer = _Grid(E, cover.marks[0], cover.rho, False, indexed)
        self._inner = _Grid(F, cover.marks[1], cover.pi, True, indexed)

    @property
    def orbit_counts(self) -> tuple[int, int]:
        """Stored nonidentity representatives on the outer and inner curves."""
        return len(self._outer.rows), len(self._inner.rows)

    def to_inner(self, point: Endpoint | Eis, *, shift: Eis = ZERO) -> PointTransfer:
        """Transfer an outer point or address. A shift selects another source lift."""
        return self.cover.to_inner(self._outer.locate(point), shift=shift)

    def to_outer(self, point: Endpoint | Eis, *, shift: Eis = ZERO) -> PointTransfer:
        """Transfer an inner point or address, optionally with a saved return_shift."""
        return self.cover.to_outer(self._inner.locate(point), shift=shift)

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
