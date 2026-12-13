"""Relative motion on a j=0 curve. Offsets are points, not scalar indices."""
from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

from .base import Element, Point
from .curve import Curve
from .eisenstein import Eis, ONE, UNITS
from .frame import Frame
from .hurwitz import Hurwitz, OrientedMetrics
from .point_relations import neg

if TYPE_CHECKING:
    from .chord_chart import ChordChart
    from .chord_motion import ChordMotion

Endpoint = Point | Element


def _curve(curve: Curve | None, P: Endpoint, R: Endpoint) -> Curve:
    if curve is None:
        for endpoint in (P, R):
            if isinstance(endpoint, Element) and endpoint.curve is not None:
                return endpoint.curve
        raise ValueError("pass curve= for raw point coordinates")
    return curve


def _point(E: Curve, P: Endpoint) -> Point:
    if isinstance(P, Element):
        if P.curve is not E:
            raise ValueError("point belongs to a different curve")
        P = P.xy()
    if P is None:
        return None
    x, y = P
    if not E.on_curve(P):
        raise ValueError("point is off the curve")
    return x % E.p, y % E.p


def _rotate(E: Curve, unit: Eis, P: Point) -> Point:
    # UNITS is ordered as 1,w,w^2,-1,-w,-w^2.
    sign, power = divmod(UNITS.index(unit), 3)
    for _ in range(power):
        P = E.phi(P)
    return neg(E, P) if sign else P


@dataclass(frozen=True)
class Motion:
    """P -> [unit]P + offset. The default is the identity motion."""

    curve: Curve
    unit: Eis = ONE
    offset: Point = None

    def __post_init__(self):
        if isinstance(self.unit, int):
            object.__setattr__(self, "unit", Eis(self.unit))
        if self.unit not in UNITS:
            raise ValueError("expected an Eisenstein unit")
        object.__setattr__(self, "offset", _point(self.curve, self.offset))

    @classmethod
    def between(cls, P: Endpoint, R: Endpoint, *, curve: Curve | None = None) -> Motion:
        """The unique pure translation sending P to R."""
        E = _curve(curve, P, R)
        return cls(E, ONE, E.add(_point(E, R), neg(E, _point(E, P))))

    @classmethod
    def candidates(cls, P: Endpoint, R: Endpoint, *more: tuple[Endpoint, Endpoint],
                   curve: Curve | None = None) -> tuple[Motion, ...]:
        """All CM-unit motions matching P -> R and any further correspondences."""
        E = _curve(curve, P, R)
        source, target = _point(E, P), _point(E, R)
        checks = [(_point(E, x), _point(E, y)) for x, y in more]
        result = []
        for unit in UNITS:
            offset = E.add(target, neg(E, _rotate(E, unit, source)))
            motion = cls(E, unit, offset)
            if all(motion(x) == y for x, y in checks):
                result.append(motion)
        return tuple(result)

    @classmethod
    def from_correspondences(cls, first: tuple[Endpoint, Endpoint],
                             *more: tuple[Endpoint, Endpoint],
                             curve: Curve | None = None) -> Motion:
        """Recover a unique motion, rejecting inconsistent or ambiguous data."""
        matches = cls.candidates(*first, *more, curve=curve)
        if not matches:
            raise ValueError("inconsistent correspondences")
        if len(matches) != 1:
            raise ValueError(f"ambiguous correspondences: {len(matches)} motions match")
        return matches[0]

    def __call__(self, P: Endpoint) -> Point:
        return self.curve.add(_rotate(self.curve, self.unit, _point(self.curve, P)), self.offset)

    def __mul__(self, other: Motion) -> Motion:
        """A * B applies B first."""
        if self.curve is not other.curve:
            raise ValueError("motions must use the same curve")
        return Motion(self.curve, self.unit * other.unit, self(other.offset))

    def compose(self, other: Motion) -> Motion:
        """Return self after other, equivalent to self * other."""
        return self * other

    def inverse(self) -> Motion:
        u = self.unit.conj()
        return Motion(self.curve, u, _rotate(self.curve, u, neg(self.curve, self.offset)))

    def power(self, n: int) -> Motion:
        if self.unit == ONE:
            return Motion(self.curve, ONE, self.curve.mul(n, self.offset))
        # For any nonidentity unit the geometric sum over six terms vanishes.
        result = Motion(self.curve)
        for _ in range(n % 6):
            result = self * result
        return result

    def displacement(self, at: Endpoint = None) -> Point:
        """Return g(at)-at. At the group origin this is the offset."""
        if at is None:
            return self.offset
        P = _point(self.curve, at)
        return self.curve.add(self(P), neg(self.curve, P))

    def frame(self, at: Endpoint = None) -> Frame:
        return Frame.from_xy(self.curve, self.displacement(at))

    def quaternion(self, at: Endpoint = None) -> Hurwitz | None:
        """Canonical lift of the displacement. O has no affine lift."""
        f = self.frame(at)
        return None if f.word is None else Hurwitz.from_eis_coords(*f.vector)

    def metrics(self, at: Endpoint = None) -> OrientedMetrics | None:
        q = self.quaternion(at)
        return None if q is None else q.metrics()

    def symmetries(self, at: Endpoint = None) -> tuple[Eis, ...]:
        """The CM units fixing this displacement (its stabilizer)."""
        D = self.displacement(at)
        return tuple(u for u in UNITS if _rotate(self.curve, u, D) == D)

    def in_chart(self, chart: ChordChart) -> ChordMotion:
        """Conjugate by U=P+H. Centering changes a rotation's offset."""
        from .chord_motion import ChordMotion
        if self.curve is not chart.curve:
            raise ValueError("chart belongs to a different curve")
        shift = Motion(self.curve, ONE, chart.H)
        centered = shift * self * shift.inverse()
        return ChordMotion(chart, centered.unit, centered.offset)
