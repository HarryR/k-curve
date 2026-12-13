"""Marked chords on a j=0 curve and the pencil of lines through a fixed Q."""
from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from typing import Iterator

from .base import Point
from .cell import J, TAU, LatticeAction, StarProfile
from .chord import Affine, Chord
from .curve import Curve
from .frame import Frame
from .hurwitz import Hurwitz
from .point_relations import neg

ADVANCE = J * TAU


@dataclass(frozen=True)
class Line:
    """Normalized homogeneous coefficients, with the affine chart Z=1."""

    A: int
    B: int
    C: int

    @classmethod
    def normalized(cls, p: int, a: int, b: int, c: int) -> Line:
        if b % p:
            k = -pow(b, -1, p)
        elif a % p:
            k = pow(a, -1, p)
        else:
            k = pow(c, -1, p)
        return cls(a*k % p, b*k % p, c*k % p)

    def contains(self, curve: Curve, point: Point) -> bool:
        if point is None:  # O = [0:1:0]
            return self.B % curve.p == 0
        x, y = point
        return (self.A*x + self.B*y + self.C) % curve.p == 0

    def transport(self, curve: Curve, action: LatticeAction) -> Line:
        """Dual action on the coordinate plane. The cubic may also move."""
        m = action.as_move()
        if m is None:
            raise ValueError("plane transport requires an Eisenstein matrix")
        a, b, c, d = map(curve.ev, (m.a, m.b, m.c, m.d))
        return Line.normalized(curve.p, d*self.A - c*self.B, a*self.B - b*self.A,
                               (a*d - b*c)*self.C)


@dataclass(frozen=True)
class ChordFrame:
    """Oriented by the ordered endpoints. The group action uses (P,-Q)."""

    curve: Curve
    P: Point
    Q: Point

    def __post_init__(self):
        if not self.curve.on_curve(self.P) or not self.curve.on_curve(self.Q):
            raise ValueError("both endpoints must lie on the curve")

    @cached_property
    def chord(self) -> Chord | None:
        if self.P is None or self.Q is None:
            return None
        return Chord.through(self.curve, self.P, self.Q)

    @property
    def signed_pair(self) -> tuple[Point, Point]:
        return self.P, neg(self.curve, self.Q)

    @property
    def third(self) -> Point:
        if self.chord is None:
            return neg(self.curve, self.Q if self.P is None else self.P)
        return self.chord.third

    @property
    def triple(self) -> tuple[Point, Point, Point]:
        return self.P, self.Q, self.third

    @property
    def line(self) -> Line:
        if self.chord is None:
            finite = self.Q if self.P is None else self.P
            if finite is None:
                return Line(0, 0, 1)  # tangent at O
            return Line.normalized(self.curve.p, 1, 0, -finite[0])
        if self.chord.slope is None:
            return Line.normalized(self.curve.p, 1, 0, -self.chord.offset)
        return Line.normalized(self.curve.p, self.chord.slope, -1, self.chord.offset)

    @property
    def parameter(self) -> int | None:
        """lambda in R=P+lambda*(Q-P) on a nonvertical affine secant."""
        if self.P is None or self.Q is None or self.third is None or self.P == self.Q:
            return None
        p = self.curve.p
        return (self.third[0]-self.P[0]) * pow(self.Q[0]-self.P[0], -1, p) % p

    @cached_property
    def quaternion(self) -> Hurwitz | None:
        """Canonical lift of the oriented displacement or tangent vector."""
        if self.P is None or self.Q is None:
            return None
        return StarProfile.chord_vector(self.curve, self.P, self.Q)

    @property
    def profile(self) -> StarProfile | None:
        return self.chord.profile if self.chord is not None else None

    @cached_property
    def frame(self) -> Frame | None:
        if self.quaternion is None:
            return None
        # A displacement is a lattice vector, not a point on the cubic.
        return Frame.from_vector(None, *self.quaternion.eis_coords())

    def apply(self, action: LatticeAction) -> ChordFrame:
        P, minus_Q = action.point_pair(self.curve, *self.signed_pair)
        return ChordFrame(self.curve, P, neg(self.curve, minus_Q))

    def walk(self, steps: int) -> Iterator[ChordFrame]:
        """Yield the initial frame and each of 'steps' advances by Q."""
        if steps < 0:
            raise ValueError("steps must be nonnegative")
        current = self
        yield current
        for _ in range(steps):
            current = current.apply(ADVANCE)
            yield current

    def state(self) -> ChordState:
        """Select the moving endpoint among the two residual roots."""
        if self.Q is None:
            raise ValueError("the fixed anchor must be affine")
        if self.P is None:
            return ChordState(None, 1)
        m = self.chord.slope
        if m is None:
            return ChordState(None, 0)
        d = (self.P[0] - self.Q[0]) % self.curve.p
        return ChordState.at_root(self.curve, self.Q, m, d)


@dataclass(frozen=True, slots=True)
class ChordState:
    """Slope and one branch bit, relative to a known affine anchor Q.

    For y=b+m(x-a) through Q=(a,b), the residual roots d=x-a satisfy
    d^2 + (3a-m^2)d + 3a^2-2bm = 0. Sort residues in [0,p).
    For the vertical line the branches are -Q and O, respectively.
    """

    slope: int | None
    branch: int

    def __post_init__(self):
        if self.branch not in (0, 1):
            raise ValueError("branch must be 0 or 1")

    @classmethod
    def at_root(cls, curve: Curve, Q: Affine, m: int, d: int) -> ChordState:
        other = (m*m - 3*Q[0] - d) % curve.p
        return cls(m, int(d > other))

    def _roots(self, curve: Curve, Q: Affine) -> tuple[int, int]:
        """Return the selected root and the other root in traversal order."""
        from sympy.ntheory import sqrt_mod
        a, b = Q
        m, p = self.slope, curve.p
        if m is None or not 0 <= m < p:
            raise ValueError("a finite slope must be a canonical field residue")
        s = (m*m - 3*a) % p
        disc = (s*s - 4*(3*a*a - 2*b*m)) % p
        root = sqrt_mod(disc, p)
        if root is None or (root == 0 and self.branch):
            raise ValueError("no such residual intersection")
        lo, hi = sorted(((s + sign*int(root)) * ((p+1)//2)) % p for sign in (-1, 1))
        return (hi, lo) if self.branch else (lo, hi)

    def resolve(self, curve: Curve, Q: Affine) -> ChordFrame:
        if Q is None or not curve.on_curve(Q):
            raise ValueError("the fixed anchor must be an affine curve point")
        if self.slope is None:
            P = None if self.branch else neg(curve, Q)
        else:
            d, _ = self._roots(curve, Q)
            P = ((Q[0]+d) % curve.p, (Q[1]+self.slope*d) % curve.p)
        return ChordFrame(curve, P, Q)

    def advance(self, curve: Curve, Q: Affine) -> ChordState:
        """Follow the other root and reflect it. No group addition or point decoding."""
        if Q is None or not curve.on_curve(Q):
            raise ValueError("the fixed anchor must be an affine curve point")
        a, b = Q
        p = curve.p
        if self.slope is None:
            if not self.branch:  # -Q -> O
                return ChordState(None, 1)
            if not b:  # O -> Q = -Q
                return ChordState(None, 0)
            m = 3*a*a * pow(2*b, -1, p) % p  # O -> Q, tangent
            return ChordState.at_root(curve, Q, m, 0)
        _, other = self._roots(curve, Q)
        if other == 0:  # third intersection Q, so the next point is -Q
            return ChordState(None, 0)
        m = (-self.slope - 2*b*pow(other, -1, p)) % p
        return ChordState.at_root(curve, Q, m, other)
