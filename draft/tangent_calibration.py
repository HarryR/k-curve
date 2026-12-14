"""Fit first-level jet tangent readings on marked affine points (note 195)."""
from dataclasses import dataclass

from .affine_jet import AffineJet


def tangent_coordinates(curve, point):
    """Return the zero-offset tangent and its coefficient of model offset."""
    if point is None or not curve.on_curve(point) or not point[1] % curve.p:
        raise ValueError("expected a finite point with nonzero y")
    x, y = point
    p = curve.p
    return AffineJet(curve).tangent(point), x*pow(6*curve.b*y, -1, p) % p


@dataclass(frozen=True)
class TangentCalibration:
    """Residues for reading = origin + scale * tangent on model offset."""
    scale: int
    offset: int
    origin: int

    def read(self, curve, point):
        return (self.origin + self.scale*AffineJet(curve, self.offset).tangent(point)) % curve.p

    @classmethod
    def fit(cls, curve, observations):
        """Three ordered (point, reading) pairs. Reject singular frames and zero scale."""
        p = curve.p
        rows = [(*tangent_coordinates(curve, P), r) for P, r in observations]
        if len(rows) != 3:
            raise ValueError("expected three observations")
        (a,b,r), (c,d,s), (e,f,t) = rows
        det = ((c-a)*(f-b) - (e-a)*(d-b)) % p
        if not det:
            raise ValueError("collinear tangent coordinates")
        inv = pow(det, -1, p)
        scale = ((s-r)*(f-b) - (t-r)*(d-b))*inv % p
        product = ((c-a)*(t-r) - (e-a)*(s-r))*inv % p
        if not scale:
            raise ValueError("no nonzero scale fits these readings")
        return cls(scale, product*pow(scale, -1, p) % p, (r-scale*a-product*b) % p)
