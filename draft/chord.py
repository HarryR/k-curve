"""Follow affine chords while retaining the location lost by direction profiles."""
from __future__ import annotations

from dataclasses import dataclass

from .base import Point
from .cell import StarProfile
from .curve import Curve

Affine = tuple[int, int]


def alignment(curve: Curve, P: Affine, Q: Affine) -> int:
    """Relative field scale using x as pivot, or y on the vertical axis."""
    return (Q[0] or Q[1]) * pow(P[0] or P[1], -1, curve.p) % curve.p


@dataclass(frozen=True, slots=True)
class Chord:
    """One resolved branch. For a vertical line, offset is its constant x."""

    curve: Curve
    P: Affine
    Q: Affine
    profile: StarProfile
    slope: int | None
    offset: int
    third: Point

    @classmethod
    def through(cls, curve: Curve, P: Affine, Q: Affine) -> Chord:
        profile = StarProfile.chord(curve, P, Q)
        x, y = P
        if profile.gram()[0] == 0:
            return cls(curve, P, Q, profile, None, x, None)
        m = profile.slope(curve)
        c = (y - m*x) % curve.p
        x3 = (m*m - x - Q[0]) % curve.p
        return cls(curve, P, Q, profile, m, c, (x3, (m*x3 + c) % curve.p))

    @classmethod
    def candidates(cls, curve: Curve, first: StarProfile, second: StarProfile,
                   *, ratio: int | None = None) -> tuple[Chord, ...]:
        """Resolve both profile fibers, optionally imposing their relative scale."""
        if ratio is None:
            left, right = first.points(curve), second.points(curve)
            return tuple(cls.through(curve, P, Q) for P in left for Q in right)

        p = curve.p
        r = ratio % p
        if not r:
            return ()
        # P = s(a,b), Q = s(c,d). Subtract the two curve equations
        # and cancel s^2. Only equal x-cubes can leave s undetermined.
        a, b = (1, first.slope(curve)) if first.gram()[0] else (0, 1)
        c, d = (r, r*second.slope(curve) % p) if second.gram()[0] else (0, r)
        delta = (a**3 - c**3) % p
        num = (b*b - d*d) % p
        if delta:
            scales = (num * pow(delta, -1, p) % p,)
        elif num:
            return ()
        else:
            scales = tuple(x or y for x, y in first.points(curve))

        result = []
        for s in scales:
            P, Q = (s*a % p, s*b % p), (s*c % p, s*d % p)
            if (curve.on_curve(P) and curve.on_curve(Q)
                    and StarProfile.point(curve, P) == first
                    and StarProfile.point(curve, Q) == second):
                result.append(cls.through(curve, P, Q))
        return tuple(result)

    @property
    def sum_point(self) -> Point:
        """Reflect the third intersection in the x-axis."""
        if self.third is None:
            return None
        x, y = self.third
        return x, -y % self.curve.p

    def follow(self, next_profile: StarProfile) -> tuple[Chord, ...]:
        """Keep the exact sum as the next anchor, branching only on the new input."""
        anchor = self.sum_point
        if anchor is None:
            raise ValueError("a vertical chord sums to infinity; the next sum is the new point")
        return tuple(Chord.through(self.curve, anchor, Q)
                     for Q in next_profile.points(self.curve))
