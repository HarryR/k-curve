"""Integer phases on the four named k1 common covers. See note 129."""
from fractions import Fraction
from math import gcd

from .base import Point
from .curve import Curve
from .eisenstein import Eis, UNITS
from .motion import Endpoint, _point
from .tangent_walk import TangentWalk

# Complete prime factors with multiplicity, in order N-1, p-1. TangentWalk
# checks both products and primality before deriving the two motion periods.
FACTORS = {
    "secp160k1": (
        (2, 3, 5, 8837, 42918291593381467397, 128449012680369359431471),
        (2, 3, 5, 7, 113, 61588775277324185343602394973294691093621473)),
    "secp192k1": (
        (2, 2, 3, 13, 13, 17, 31, 41, 143250697377609490729449607267616635304860109419231),
        (2, 3, 7, 11, 1295233555201613, 10489845818524887021689201254173392444641)),
    "secp224k1": (
        (2, 3, 4493324444525106632444502514503273391085054513853345758165826444713),
        (2, 2, 3, 3, 7, 3137, 82837, 42252061, 9743875111334057846550285755748171501325144788037)),
    "secp256k1": (
        (2,)*6 + (3, 149, 631, 107361793816595537, 174723607534414371449,
                  341948486974166000522343609283189),
        (2, 3, 7, 13441, 205115282021455665897114700593932402728804164701536103180137503955397371)),
}


class K1Phase:
    """Common CRT coordinate with unit tick (1, 1) and motion H or its conjugate.

    The integer tick carries the two supplied labels. It is independent of
    which affine mark is chosen on the companion. A motion exponent, a tick
    and an orbit number are three distinct quantities.
    """

    def __init__(self, name: str, *, conjugate: bool = False):
        point_factors, field_factors = FACTORS[name]
        E = self.curve = Curve.named(name)
        self.modulus = E.order * E.p
        self.period = E.annihilator() * E.pi
        self._outer = E.p * pow(E.p, -1, E.order)
        self._frequency = self.period.conj().a
        self._inverse = pow(self._frequency, -1, self.modulus)
        H = Eis(6, 3)
        self.step = H.conj() if conjugate else H
        w = self.walk = TangentWalk(E, E.generator(), step=self.step,
                                    point_factors=point_factors, field_factors=field_factors)
        self.multiplier = self.tick(self.step)
        self.orbits = (E.order-1)*(E.p-1) // w.period
        # Each orbit contributes g signatures. Verify the chosen transverse
        # multiplier 12 actually separates the orbits for this curve.
        self._orbits = {}
        for i in range(self.orbits):
            t = pow(12, i, self.modulus)
            for _ in range(w.common):
                key = self._signature(t)
                if key in self._orbits:
                    raise ValueError("12 does not separate these H orbits")
                self._orbits[key] = i
                t = t*self.multiplier % self.modulus

    def join(self, outer: int, inner: int) -> int:
        """Combine the outer and inner labels by the Chinese remainder theorem."""
        return (inner + self._outer*(outer-inner)) % self.modulus

    def labels(self, tick: int) -> tuple[int, int]:
        return tick % self.curve.order, tick % self.curve.p

    def tick(self, address: Eis) -> int:
        """Convert a common Eisenstein address to the simultaneous unit count."""
        E = self.curve
        return self.join(E.scalar_ev(address), E.ev(address))

    def address(self, tick: int) -> Eis:
        return Eis(tick) % self.period

    def lift_scalar(self, scalar: int, correction: int = 0) -> int:
        """Common multiplier from a centered outer scalar and an inner correction.

        The default respects sign and CM rotations. Use split_scalar to keep
        the correction when combining actions (note 134).
        """
        E = self.curve
        centered = Eis(scalar % E.order) % E.annihilator()
        return self.join(scalar, E.ev(centered) + correction)

    def split_scalar(self, multiplier: int) -> tuple[int, int]:
        """Outer scalar and displacement of its inner multiplier from the center."""
        scalar, inner = self.labels(multiplier)
        return scalar, (inner - self.lift_scalar(scalar)) % self.curve.p

    def scalar_loop(self, steps: int) -> int:
        """Take the centered shortcut for H^steps, then undo the full motion."""
        outer = pow(self.walk.scalar, steps % self.walk.point_period, self.curve.order)
        return self.advance(self.lift_scalar(outer), -steps)

    def first_integer_crossing(self) -> int:
        """First positive integer outside the centered outer hexagon (note 135)."""
        rho = self.curve.annihilator()
        support = max((rho*u).trace() for u in UNITS)
        return self.curve.order // support + 1

    def addition_carry(self, a: int, b: int) -> Eis:
        """Lattice carry whose inner residue is lift(a+b) minus lift(a)+lift(b)."""
        rho = self.curve.annihilator()
        return (Eis(a) % rho + Eis(b) % rho).round_div(rho)

    def addition_loop(self, a: int, b: int) -> int:
        """Center a+b, then undo the sum of the centered multipliers, if invertible."""
        via_sum = (self.lift_scalar(a) + self.lift_scalar(b)) % self.modulus
        if gcd(via_sum, self.modulus) != 1:
            raise ValueError("the sum of the lifted multipliers is not invertible")
        return self.lift_scalar(a+b)*pow(via_sum, -1, self.modulus) % self.modulus

    def angle(self, tick: int) -> int:
        """Numerator of the first signed turn, modulo the common grid size."""
        return tick*self._frequency % self.modulus

    def from_angle(self, numerator: int) -> int:
        return numerator*self._inverse % self.modulus

    def loop_turn_change(self, loop: int, inner: int) -> Fraction:
        """Signed first-turn change for a loop fixing the outer point (note 136).

        The inner label suffices because the outer contribution cancels.
        """
        outer, gamma = self.labels(loop)
        if outer != 1 or not gamma:
            raise ValueError("expected an invertible loop fixing the outer component")
        E = self.curve
        ticks = -E.pi.conj().a*(gamma-1)*inner % E.p
        return Fraction(ticks if 2*ticks < E.p else ticks-E.p, E.p)

    def advance(self, tick: int, steps: int) -> int:
        """Apply signed powers of the selected motion to any tick."""
        return tick * pow(self.multiplier, steps % self.walk.period, self.modulus) % self.modulus

    def scale_state(self, factor: int, point: Endpoint, coefficient: int) -> tuple[Point, int]:
        """Multiply an encoded tick (outer point, inner label) by a known factor."""
        E = self.curve
        return E.mul(factor % E.order, _point(E, point)), factor*coefficient % E.p

    def _signature(self, tick: int) -> tuple[int, int]:
        E, w = self.curve, self.walk
        return (pow(tick, w.point_period//w.common, E.order),
                pow(tick, w.tangent_period//w.common, E.p))

    def orbit(self, tick: int) -> int:
        """Return i for membership in 12^i <H> on the two nonzero components."""
        if gcd(tick, self.modulus) != 1:
            raise ValueError("orbit number requires both labels to be nonzero")
        return self._orbits[self._signature(tick)]
