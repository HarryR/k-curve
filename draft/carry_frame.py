"""Local changes of frame for the seven-valued labellings of note 113."""
from __future__ import annotations

from .curve import Curve
from .eisenstein import Eis, ONE, UNITS, ZERO

Readings = tuple[int, int, int]


class CarryFrame:
    """Normalize readings of one admissible labelling at X, 2X and 4X.

    The reference triple is measured at the mark R. Admissibility (note 113)
    is a global hypothesis. Local checks can reject some inconsistent triples
    but cannot prove that the supplying function satisfies it.
    """

    def __init__(self, curve: Curve, reference: Readings):
        from sympy import isprime

        p, n = curve.p, curve.order
        if p <= 16 or n <= 3 or p == n or not isprime(p) or not isprime(n):
            raise ValueError("expected distinct prime sizes with p > 16 and N > 3")
        self.curve = curve
        self._units = {curve.ev(u): u for u in (ZERO, *UNITS)}
        if reference[0] % p != 1:
            raise ValueError("the reference must have first reading 1")
        self.anchor = self.lift(reference)
        # pi = 1 mod rho. The anchor 1 + pi*u therefore acts as 1 + u.
        u = (self.anchor - ONE) / curve.pi
        if u not in (ZERO, *UNITS) or u == -ONE:
            raise ValueError("incompatible reference lift")
        self.factor = ONE + u
        self._inverse = self.factor.conj() * pow(self.factor.norm(), -1, n)

    def lift(self, readings: Readings) -> Eis:
        """Find the unreduced address from three field readings, with exact rounding."""
        E = self.curve
        a, b, c = (int(t) % E.p for t in readings)
        try:
            q0 = self._units[(b-2*a) % E.p]
            q1 = self._units[(c-2*b) % E.p]
        except KeyError as exc:
            raise ValueError("doubling correction outside the seven allowed values") from exc
        rho = E.annihilator()
        w = E.lift(a)
        # 4z belongs to 4w + 4*pi*O and is within sqrt(N) of rho*(2q0+q1).
        z = w + E.pi * (rho*(2*q0+q1)-4*w).round_div(4*E.pi)
        z2 = 2*z - rho*q0
        z4 = 2*z2 - rho*q1
        if any(t.norm() >= E.order for t in (z, z2, z4)):
            raise ValueError("readings violate the address bound")
        return z

    def center(self, readings: Readings) -> Eis:
        """Express the address in the reference frame and reduce to its hexagon."""
        return (self.lift(readings)*self._inverse) % self.curve.annihilator()

    def label(self, readings: Readings) -> int:
        """The centered field reading in the marked frame."""
        return self.curve.ev(self.center(readings))
