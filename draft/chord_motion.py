"""Compose actions on U=P+H for a fixed chord chart with 2H=Q."""
from __future__ import annotations

from dataclasses import dataclass, field

from .base import Point
from .chord_chart import ChordChart, Projective
from .chord_frame import ChordState
from .eisenstein import Eis, ONE
from .motion import Motion
from .point_relations import neg


@dataclass(frozen=True)
class ChordMotion:
    """U -> unit*U + offset. As with LatticeAction, A*B applies B first."""

    chart: ChordChart
    unit: Eis = ONE
    offset: Point = None

    centered: Motion = field(init=False, repr=False, compare=False)

    def __post_init__(self):
        motion = Motion(self.chart.curve, self.unit, self.offset)
        object.__setattr__(self, "centered", motion)
        object.__setattr__(self, "unit", motion.unit)
        object.__setattr__(self, "offset", motion.offset)

    def to_motion(self) -> Motion:
        """Express this centered motion back in ordinary point coordinates."""
        shift = Motion(self.chart.curve, ONE, self.chart.H)
        return shift.inverse() * self.centered * shift

    @classmethod
    def between(cls, chart: ChordChart, start: ChordState, end: ChordState) -> ChordMotion:
        """Recover a translation from two oriented observations."""
        move = Motion.between(chart.centered(start), chart.centered(end), curve=chart.curve)
        return cls(chart, ONE, move.offset)

    @classmethod
    def translations(cls, chart: ChordChart, start: Projective,
                     end: Projective) -> tuple[ChordMotion, ...]:
        """All distinct translations compatible with two unoriented slopes."""
        from sympy.ntheory import sqrt_mod
        E = chart.curve

        def fiber(slope):
            x = chart.to_x(slope)
            if x is None:
                return (None,)
            return tuple((x, int(y)) for y in sqrt_mod(x**3 + E.b, E.p, all_roots=True))

        left, right = fiber(start), fiber(end)
        offsets = dict.fromkeys(E.add(V, neg(E, U)) for U in left for V in right)
        return tuple(cls(chart, ONE, T) for T in offsets)

    @classmethod
    def advance(cls, chart: ChordChart, steps: int = 1) -> ChordMotion:
        """Prepare a known stride once, for reuse at any centered point."""
        return cls(chart, ONE, chart.curve.mul(steps, chart.Q))

    def __call__(self, U: Point) -> Point:
        return self.centered(U)

    def __mul__(self, other: ChordMotion) -> ChordMotion:
        if self.chart != other.chart:
            raise ValueError("motions must use the same centered chart")
        m = self.centered * other.centered
        return ChordMotion(self.chart, m.unit, m.offset)

    def inverse(self) -> ChordMotion:
        m = self.centered.inverse()
        return ChordMotion(self.chart, m.unit, m.offset)

    def power(self, n: int) -> ChordMotion:
        m = self.centered.power(n)
        return ChordMotion(self.chart, m.unit, m.offset)

    def on_state(self, state: ChordState) -> ChordState:
        return self.chart.state(self(self.chart.centered(state)))

    def on_slopes(self, previous: Projective, current: Projective) -> tuple[Projective, Projective]:
        """Return the two consecutive forward-walk slopes ending at the image.

        The first output is the slope at U'-Q, even for a reversing motion.
        """
        C = self.chart
        U = self(C.from_slopes(previous, current))
        before = C.curve.add(U, neg(C.curve, C.Q))
        return (C.to_slope(None if before is None else before[0]),
                C.to_slope(None if U is None else U[0]))
