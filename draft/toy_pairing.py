"""Small j=0 pairing examples with explicit Frobenius eigenlines."""
from __future__ import annotations

from random import Random
from typing import Iterator

from .curve import Curve
from .extension import ExtensionCurve, Fqe, FqPoint
from .family import Family


def _degree(p: int, r: int) -> int:
    """Only degrees supported by this toy implementation, zero otherwise."""
    return next((k for k in range(1, 17) if pow(p, k, r) == 1), 0)


def _family_order(family: Family, u: int) -> int:
    from sympy import isprime

    p, r = family.prime(u), family.subgroup_order(u)
    if not (r and p > 3 and p % 3 == 1 and isprime(p) and isprime(r)
            and (p + 1 - family.trace(u)) % r == 0 and _degree(p, r) == 12):
        raise ValueError("expected a BN or BLS12 seed with prime p and r and k=12")
    return r


class ToyPairing:
    """Reduced Tate pairing on the order-r lines of Frobenius eigenvalues 1 and p.

    G1 and G2 are points of the same ExtensionCurve EC. The base curve's
    full order may differ from r. GT is the pairing of these two marks.
    """

    @staticmethod
    def seeds(family: Family, limit: int = 10) -> Iterator[int]:
        """BN/BLS12 seeds in [-limit, limit] by magnitude, negative first."""
        for i in range(1, limit + 1):
            for u in (-i, i):
                try:
                    _family_order(family, u)
                except ValueError:
                    continue
                yield u

    @classmethod
    def from_family(cls, family: Family, u: int) -> ToyPairing:
        """Select the family twist matching the trace, then clear its cofactor."""
        r = _family_order(family, u)
        return cls(family.curve(u), r)

    def __init__(self, curve: Curve, r: int):
        from sympy import isprime

        p = curve.p
        if not (isprime(r) and r != p and curve.order % r == 0):
            raise ValueError("r must be a prime divisor of the curve order distinct from p")
        self.r = r
        self.h = curve.order // r
        self.k = _degree(p, r)
        if not 2 <= self.k <= 16:
            raise ValueError("toy examples require embedding degree 2 through 16")
        # This simple cofactor projection assumes the r-primary part is E[r].
        h_ext, rem = divmod(curve.order_over(self.k), r*r)
        if rem or h_ext % r == 0:
            raise ValueError("expected exactly r^2 dividing the extension curve order")
        self.EC = ExtensionCurve(curve, self.k)
        self.G1 = self._base_mark(curve)
        self.G2 = self._extension_mark(h_ext)
        self.GT = self.pair(self.G1, self.G2)
        one = self.EC.F.one()
        if self.GT == one or self.GT ** r != one:
            raise ValueError("pairing failed to produce a generator of mu_r")

    def _base_mark(self, curve: Curve) -> FqPoint:
        from sympy import sqrt_mod

        for x in range(curve.p):
            y = sqrt_mod(x**3 + curve.b, curve.p)
            if y is not None:
                point = curve.mul(self.h, (x, int(y)))
                if point is not None:
                    return self.EC.embed(point)
        raise ValueError("no nonzero base subgroup point")

    def _extension_mark(self, h_ext: int) -> FqPoint:
        F = self.EC.F
        rng = Random(F.q + self.r)
        for _ in range(128):
            x = F([rng.randrange(F.p) for _ in range(self.k)])
            point = self.EC.point_from_x(x)
            if point is not None:
                torsion = self.EC.mul(h_ext, point)
                Q = self.EC.eigen_component(torsion, self.r, F.p % self.r)
                if Q is not None:
                    return Q
        raise ValueError("no nonzero second eigenline point found")

    def pair(self, P: FqPoint, Q: FqPoint) -> Fqe:
        """Evaluate on G1 x G2, allowing the identity in either slot."""
        for point, eigen in ((P, 1), (Q, self.EC.F.p % self.r)):
            if point is not None and self.EC.eigenvalue_of(point, self.r) != eigen:
                raise ValueError("wrong Frobenius eigenline for pairing input")
        return self.EC.tate_pairing(P, Q, self.r)
