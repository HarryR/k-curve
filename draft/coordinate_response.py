"""Coordinate observations in a fixed invariant tangent frame (note 181)."""
from dataclasses import dataclass

from .motion import _point


@dataclass(frozen=True)
class CoordinateResponse:
    """A coordinate and its derivative along (2y,3x²) at a finite point."""
    coordinate: str
    value: int
    derivative: int

    @classmethod
    def at(cls, curve, P, coordinate="x3"):
        P = _point(curve, P)
        if P is None:
            raise ValueError("finite point required")
        x, y = P
        if coordinate == "x":
            return cls(coordinate, x, 2*y % curve.p)
        if coordinate == "y":
            return cls(coordinate, y, 3*x*x % curve.p)
        if coordinate == "x3":
            return cls(coordinate, pow(x,3,curve.p), 6*x*x*y % curve.p)
        raise ValueError("expected x, y or x3")

    def endpoint(self, curve):
        """Invert a calibrated reading away from ramification on a j=0 model."""
        p = curve.p
        v, d = self.value % p, self.derivative % p
        if self.coordinate == "x":
            x, y = v, d*pow(2,-1,p) % p
        elif self.coordinate == "y":
            x, y = 3*(v*v-curve.b)*pow(d,-1,p) % p, v
        elif self.coordinate == "x3":
            x = d*d*pow(36*v*(v+curve.b),-1,p) % p
            y = d*pow(6*x*x,-1,p) % p
        else:
            raise ValueError("expected x, y or x3")
        P = _point(curve, (x,y))
        if self.at(curve,P,self.coordinate) != CoordinateResponse(self.coordinate,v,d):
            raise ValueError("inconsistent coordinate and derivative")
        return P
