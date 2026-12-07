"""Coordinate representation: the point as the lift (xi x, xi y) of Eis limbs.

Lift in (curve.lift), ev out (curve.ev). GLV is the carry-free limb rotation
xi(beta x) = omega . xi(x) = xi x * w; negation flips the y-limb. No scalar."""
from __future__ import annotations

from typing import TYPE_CHECKING, Optional

from .base import Element
from .eisenstein import Eis, W

if TYPE_CHECKING:
    from .base import Point
    from .curve import Curve
    from .frame import Frame
    from .topograph import AffineTopograph, Topograph2D

Limbs = Optional[tuple[Eis, Eis]]


class Coordinate(Element):
    def __init__(self, curve: "Curve", limbs: Limbs):
        self.curve = curve
        self.limbs = limbs          # (xi_x, xi_y) of Eis, or None for O

    @classmethod
    def from_xy(cls, curve: "Curve", P: Point) -> "Coordinate":
        if P is None:
            return cls(curve, None)
        x, y = P
        return cls(curve, (curve.lift(x), curve.lift(y)))

    def xy(self) -> Point:
        if self.limbs is None:
            return None
        xp, yp = self.limbs
        return (self.curve.ev(xp), self.curve.ev(yp))

    def coordinate(self) -> "Coordinate":
        return self

    # native conversions: the lift (xi x, xi y) IS the slope / x-node -- no field
    # round-trip (Coordinate.limbs == AffineTopograph.slope, limbs[0] == Topograph2D.v)
    def topograph(self) -> "AffineTopograph":
        if self.limbs is None:
            return super().topograph()
        from .topograph import AffineTopograph
        return AffineTopograph(self.curve, self.limbs)

    def topograph2d(self) -> "Topograph2D":
        if self.limbs is None:
            raise ValueError("no x-descent node for the identity")
        from .topograph import Topograph2D
        return Topograph2D(self.curve, self.limbs[0])

    def frame(self) -> "Frame":
        if self.limbs is None:
            return super().frame()
        from .frame import Frame
        return Frame.from_vector(self.curve, self.limbs[0], self.limbs[1])

    def chi(self, m: int) -> tuple[int, int]:
        """(chi_m(x), chi_m(y)) -- the m-th power-residue characters of the
        coordinates (quadratic m=2, cubic m=3, sextic m=6)."""
        x, y = self.xy()
        return (self.curve.chi(x, m), self.curve.chi(y, m))

    # native CM symmetries on the limbs (no field round-trip)
    def glv(self) -> "Coordinate":
        if self.limbs is None:
            return self
        xp, yp = self.limbs
        return Coordinate(self.curve, (xp * W, yp))

    def negate(self) -> "Coordinate":
        if self.limbs is None:
            return self
        xp, yp = self.limbs
        return Coordinate(self.curve, (xp, -yp))

    def __repr__(self) -> str:
        return f"Coordinate(limbs={self.limbs}, xy={self.xy()})"
