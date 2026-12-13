"""The affine tangent and the transverse dilation of a j=0 curve. See note 116."""
from __future__ import annotations

from .curve import Curve
from .hurwitz import Hurwitz
from .motion import Endpoint, _point

Vector = tuple[int, int]
Triple = tuple[int, int, int]


class TangentFrame:
    """Basis V=(2y,3x²), W=(2x,3y) of the ambient affine plane at a point."""

    def __init__(self, curve: Curve, point: Endpoint):
        P = _point(curve, point)
        if P is None:
            raise ValueError("the tangent frame requires an affine point")
        self.curve = curve
        self.point = P
        x, y = P
        p = curve.p
        self.tangent = (2*y % p, 3*x*x % p)
        self.radial = (2*x % p, 3*y % p)

    def components(self, vector: Vector) -> Vector:
        """Return a, h with vector = a V + h W. Tangency means h = 0."""
        E = self.curve
        dx, dy = vector
        vx, vy = self.tangent
        wx, wy = self.radial
        inv = pow(6*E.b, -1, E.p)
        return (dx*wy-dy*wx)*inv % E.p, (vx*dy-vy*dx)*inv % E.p

    def areas(self, vector: Vector | None = None) -> tuple[Triple, Triple]:
        """Doubled quaternion area pair of (vector, W), defaulting to (V, W)."""
        def lift(v: Vector) -> Hurwitz:
            return Hurwitz.from_eis_coords(self.curve.lift(v[0]), self.curve.lift(v[1]))

        u = lift(self.tangent if vector is None else vector)
        w = lift(self.radial)
        A = u.conj()*w - w.conj()*u
        D = u*w.conj() - w*u.conj()
        return (A.i2, A.j2, A.k2), (D.i2, D.j2, D.k2)

    @staticmethod
    def coefficient_from_dual(curve: Curve, dual: Triple) -> int:
        """Read the V component from doubled D alone, in the toolkit's fixed basis."""
        i, j, k = dual
        beta = curve.beta
        return -(i+beta*j+beta*beta*k)*pow(24*curve.b, -1, curve.p) % curve.p
