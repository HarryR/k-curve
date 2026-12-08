"""The quadratic twist and the fixed pairs of the quarter-turn Frobenius."""
from __future__ import annotations

from .curve import Curve, _module_structure
from .eisenstein import ONE
from .extension import ExtensionCurve, Fq, Fqe, FqPoint, _J0Curve
from .torus import Torus, ZETA12

FixedPair = tuple[FqPoint, FqPoint]


class QuarterTurnTwist(_J0Curve):
    """E': y² = x³ + b d³ over the standard quadratic field, with d a nonsquare."""

    def __init__(self, curve: Curve, d: tuple[int, int] | None = None):
        p = curve.p
        F = Fq(p, 2)
        self.d = F._nonsquare() if d is None else F(d)
        if d is not None and self.d.is_square():
            raise ValueError("the twist parameter must be a nonsquare in F_{p^2}")
        super().__init__(F, F.embed(curve.b) * self.d ** 3)
        self.base = curve
        self.pi = -(curve.pi ** 2)

        # For T² + m1*T + m0 = 0 and u² = a + b*T, substitute
        # T = (u² - a)/b. The polynomial is irreducible because u has degree 4.
        a, b = self.d.c
        m0, m1 = F.mod
        c0 = (a * a - a * b * m1 + b * b * m0) % p
        c2 = (b * m1 - 2 * a) % p
        quartic = Fq(p, 4, [c0, 0, c2, 0])
        self.split_curve = ExtensionCurve(curve, 4, field=quartic)
        self.u = quartic([0, 1])
        self._u2 = self.u ** 2
        self._u3 = self.u * self._u2
        self._inv_u2 = self._u2.inv()
        self._inv_u3 = self._u3.inv()
        self._inv_b = pow(b, -1, p)  # Every nonzero element of F_p is square in F_{p²}.

    def order(self) -> int:
        return (ONE - self.pi).norm()

    def group_structure(self) -> tuple[int, int]:
        return _module_structure(ONE - self.pi)

    def torus(self) -> Torus:
        """The torus with multiplier iπ, whose first fixed group models these points."""
        return Torus(ZETA12 ** 3 * self.base.torus().U)

    def embed_quadratic(self, value: Fqe) -> Fqe:
        """Embed the quadratic field by T ↦ (u² - a)/b for d = a + bT."""
        if value.F is not self.F:
            raise ValueError("element belongs to a different quadratic field")
        x, y = value.c
        c = y * self._inv_b
        return self.split_curve.F([x - self.d.c[0] * c, 0, c, 0])

    def to_quadratic(self, value: Fqe) -> Fqe:
        """Invert the embedding on the quartic field's quadratic subfield."""
        if value.F is not self.split_curve.F:
            raise ValueError("element belongs to a different quartic field")
        c0, c1, c2, c3 = value.c
        if c1 or c3:
            raise ValueError("element is outside the quadratic subfield")
        a, b = self.d.c
        return self.F([c0 + a * c2, b * c2])

    def to_kernel(self, P: FqPoint) -> FqPoint:
        """Map E'(F_{p²}) into ker(1 + F²) on the original curve over F_{p⁴}."""
        if P is None:
            return None
        if not self.is_on(P):
            raise ValueError("point is not on the quadratic twist")
        x, y = P
        return (self.embed_quadratic(x) * self._inv_u2,
                self.embed_quadratic(y) * self._inv_u3)

    def from_kernel(self, P: FqPoint) -> FqPoint:
        """Recover the twist point by scaling and descending to F_{p²}."""
        if P is None:
            return None
        if not self.split_curve.is_on(P):
            raise ValueError("point is not on the original curve over the quartic field")
        x, y = P
        return (self.to_quadratic(x * self._u2), self.to_quadratic(y * self._u3))

    def to_fixed_pair(self, P: FqPoint) -> FixedPair:
        """Represent the twist point by (R, F(R)), a pair fixed by JF."""
        R = self.to_kernel(P)
        return R, self.split_curve.frobenius(R)

    def from_fixed_pair(self, pair: FixedPair) -> FqPoint:
        """Recover a twist point from a pair fixed by JF."""
        R, S = pair
        P = self.from_kernel(R)
        if S != self.split_curve.frobenius(R):
            raise ValueError("pair is not fixed by the quarter-turn Frobenius")
        return P
