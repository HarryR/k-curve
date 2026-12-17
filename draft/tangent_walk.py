"""The phase torus of a marked CM walk. See notes/109_torus-visits.md."""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from math import gcd, prod
from typing import Iterable, Mapping

from .curve import Curve
from .eisenstein import Eis
from .motion import Endpoint, _point
from .orders import factor_powers

Factors = Iterable[int] | Mapping[int, int]


def _order(x: int, p: int, factors: Factors | None) -> int:
    """Order modulo a prime, accepting prime powers or repeated prime factors."""
    from sympy import isprime

    if factors is None:
        factors = factor_powers(p-1)
    if isinstance(factors, Mapping):
        if any(not isinstance(e, int) or not 1 <= e < p.bit_length() for e in factors.values()):
            raise ValueError("expected positive prime exponents for p-1")
        factors = tuple(r for r, e in factors.items() for _ in range(e))
    factors = tuple(factors)
    if prod(factors) != p-1 or not all(isprime(q) for q in set(factors)):
        raise ValueError("expected the complete prime factors with multiplicity")
    d = p-1
    for q in factors:
        if pow(x, d//q, p) == 1:
            d //= q
    return d


@dataclass(frozen=True)
class Visit:
    """Zero-based visit and angular slot within one joint period."""
    point: tuple[int, int]
    coefficient: int
    vector: tuple[int, int]
    point_phase: int
    tangent_phase: int
    visit: int
    slot: int
    turns: tuple[Fraction, Fraction]


class TangentWalk:
    """Forward CM walk on a prime-order j=0 curve, with a marked tangent.

    The default step is H = 6 + 3 omega. Phases count iterations from the
    same start. Slot zero is the first visit at each point during one cycle.
    Optional factors are for curve.order-1 and curve.p-1 respectively.
    """

    def __init__(self, curve: Curve, start: Endpoint, *, step: Eis | None = None,
                 initial: int = 1, point_factors: Factors | None = None,
                 field_factors: Factors | None = None):
        from sympy import isprime

        self.curve = curve
        self.start = _point(curve, start)
        p, n = curve.p, curve.order
        if self.start is None or n <= 3 or not isprime(n):
            raise ValueError("expected an affine point on a prime-order curve of order > 3")
        step = Eis(6, 3) if step is None else step
        self.initial = initial % p
        self.scalar = (step.a+step.b*curve.glv_lambda()) % n
        self.multiplier = (step.a+step.b*curve.beta) % p
        if not self.scalar or not self.multiplier:
            raise ValueError("the step must permute both points and tangent coefficients")
        self.point_period = _order(self.scalar, n, point_factors)
        self.tangent_period = _order(self.multiplier, p, field_factors) if self.initial else 1
        self.common = gcd(self.point_period, self.tangent_period)
        self.lifts = self.tangent_period // self.common
        self.period = self.point_period * self.lifts
        self.stride = (self.point_period // self.common) % self.lifts

    def at(self, steps: int) -> Visit:
        """Evaluate a supplied signed step count without enumerating the orbit."""
        E = self.curve
        j, r = divmod(steps % self.period, self.point_period)
        t = steps % self.tangent_period
        x, y = E.mul(pow(self.scalar, r, E.order), self.start)
        a = self.initial*pow(self.multiplier, t, E.p) % E.p
        v = (2*y*a % E.p, 3*x*x*a % E.p)
        turns = (Fraction(r, self.point_period), Fraction(t, self.tangent_period))
        return Visit((x, y), a, v, r, t, j, j*self.stride % self.lifts, turns)

    def at_slot(self, point_phase: int, slot: int) -> Visit:
        """Select a cross-section slot, measured from the first visit to this phase."""
        if not 0 <= point_phase < self.point_period or not 0 <= slot < self.lifts:
            raise ValueError("phase or slot out of range")
        j = slot*pow(self.stride, -1, self.lifts) % self.lifts if self.lifts > 1 else 0
        return self.at(point_phase + j*self.point_period)

    def from_phases(self, point_phase: int, tangent_phase: int) -> Visit:
        """Reconcile two measured integer clock readings by the generalized CRT."""
        if not 0 <= tangent_phase < self.tangent_period:
            raise ValueError("tangent phase out of range")
        slot, remainder = divmod(tangent_phase-point_phase, self.common)
        if remainder:
            raise ValueError("phases do not belong to the same walk")
        return self.at_slot(point_phase, slot % self.lifts)

    def coefficient(self, point: Endpoint, vector: tuple[int, int]) -> int:
        """Read dx/(2y) from an affine observation without using a phase."""
        P = _point(self.curve, point)
        if P is None:
            raise ValueError("expected an affine point")
        x, y = P
        dx, dy = vector
        p = self.curve.p
        if (2*y*dy-3*x*x*dx) % p:
            raise ValueError("vector is not tangent to the curve here")
        return dx*pow(2*y, -1, p) % p

    def tag(self, point_phase: int, point: Endpoint, vector: tuple[int, int]) -> int:
        """Validate an observed vector and label its lift relative to the first visit.

        The tag is a field element, not a phase index. For a zero initial
        vector the unique allowed vector has the identity tag.
        """
        if not 0 <= point_phase < self.point_period:
            raise ValueError("point phase out of range")
        base = self.at(point_phase)
        if _point(self.curve, point) != base.point:
            raise ValueError("point does not match the supplied phase")
        p = self.curve.p
        a = self.coefficient(base.point, vector)
        if not self.initial and not a:
            return 1
        if not self.initial or not a:
            raise ValueError("vector is outside this lifted orbit")
        tag = a*pow(base.coefficient, -1, p) % p
        if pow(tag, self.lifts, p) != 1:
            raise ValueError("vector is outside this lifted orbit")
        return tag
