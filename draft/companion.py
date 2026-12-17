"""Paired CM actions, translations and labels on prime-order j=0 curves."""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction

from .base import Point
from .curve import Curve
from .eisenstein import ONE, UNITS, ZERO, Eis
from .motion import Endpoint, _point
from .orders import OrderFactors

Pair = tuple[Point, Point]
Turns = tuple[Fraction, Fraction, Fraction]


def _turns(z: Eis, period: Eis) -> Turns:
    """Three exact circular coordinates of z/period modulo Z[omega]."""
    num = z * period.conj()
    n = period.norm()
    s, t = Fraction(num.a % n, n), Fraction(num.b % n, n)
    return s, t, (s-t) % 1


class CompanionPair:
    """Represent a transported tangent coefficient a by [a]S on the second curve.

    The curves exchange field size and group order. Choosing S fixes the
    coefficient scale. Both components use None for their own identity.
    """

    def __init__(self, curve: Curve, companion: Curve, generator: Endpoint):
        from sympy import isprime

        p, n = curve.p, curve.order
        if (p == n or min(p, n) <= 3 or (companion.p, companion.order) != (n, p)
                or not isprime(p) or not isprime(n)):
            raise ValueError("expected curves with exchanged, distinct prime sizes")
        if companion.pi != (1-curve.pi).conj():
            raise ValueError("incompatible Frobenius orientations")
        self.curve = curve
        self.companion = companion
        self.generator = _point(companion, generator)
        if self.generator is None:
            raise ValueError("expected a nonzero companion generator")

    @classmethod
    def named(cls, name: str) -> CompanionPair:
        """Use the same model and companion mark as EisensteinCover.named."""
        from .cover import EisensteinCover
        return EisensteinCover.named(name).pair

    @property
    def order_factors(self) -> OrderFactors:
        """Use the outer orientation. The companion reverses p and q."""
        return self.curve.order_factors

    def encode(self, point: Endpoint, coefficient: int) -> Pair:
        """Embed the marked tangent state in the product group."""
        return (_point(self.curve, point),
                self.companion.mul(coefficient % self.curve.p, self.generator))

    def source_turns(self, k: int) -> Turns:
        """Three phases of a supplied source label in the marked orientation."""
        return _turns(Eis(k % self.curve.order), self.curve.annihilator())

    def companion_turns(self, coefficient: int) -> Turns:
        """Three phases of the companion address a/pi in note 115's common orientation."""
        E = self.curve
        return _turns(Eis(coefficient % E.p), E.pi)

    def difference_address(self, k: int, a: int) -> Eis:
        """Shortest address of the source minus companion phase on the common cover."""
        E = self.curve
        rho = E.annihilator()
        return (E.pi*(k % E.order) - rho*(a % E.p)) % (rho*E.pi)

    def difference_turns(self, address: Eis) -> Turns:
        """Three phases on the common cover of note 117."""
        E = self.curve
        return _turns(address, E.annihilator()*E.pi)

    def difference_labels(self, address: Eis) -> tuple[int, int]:
        """Project a common address to its source and companion labels."""
        return self.curve.scalar_ev(address), self.curve.ev(address)

    def transfer_label(self, k: int) -> int:
        """Reduce a supplied scalar in the group hexagon, then read it modulo pi."""
        E = self.curve
        return E.ev(Eis(*E.glv_reduce(k)))

    def project_address(self, z: Eis) -> tuple[Eis, Eis]:
        """Project a marked lattice address to the other torus (note 115).

        Return the nearest target site in the common orientation and the
        centered source address. Read the target label with curve.ev(site).
        """
        E = self.curve
        rho = E.annihilator()
        site = (E.pi*z).round_div(rho)
        return site, E.pi*z - rho*site

    def label_preimages(self, label: int, doubled: int | None = None) -> tuple[int, ...]:
        """Scalar labels matching a field reading and optionally its doubled-state reading."""
        E = self.curve
        w, rho = E.lift(label), E.annihilator()
        candidates = []
        for u in (ZERO, *UNITS):
            z = w + E.pi*u
            if z % rho == z and (doubled is None or E.ev((2*z) % rho) == doubled % E.p):
                candidates.append(E.scalar_ev(z))
        return tuple(sorted(candidates))

    def _tangent_scale(self, reference: Endpoint) -> int:
        P = _point(self.curve, reference)
        if P is None:
            raise ValueError("expected an affine reference")
        x, y = P
        return -2*y*pow(x, -2, self.curve.p) % self.curve.p

    def tangent_labels(self, point: Endpoint, reference: Endpoint) -> tuple[int, int]:
        """Point-only readings d(P)/d(R) and d(2P)/d(R), with d(O) = 0."""
        E = self.curve
        P = _point(E, point)
        scale = pow(self._tangent_scale(reference), -1, E.p)
        if P is None:
            return 0, 0
        return (self._tangent_scale(P)*scale % E.p,
                self._tangent_scale(E.add(P, P))*scale % E.p)

    def tangent_preimages(self, readings: tuple[int, int], reference: Endpoint) -> tuple[Point, ...]:
        """Invert the two normalized field readings, retaining both branches if present."""
        from sympy.ntheory import sqrt_mod

        E = self.curve
        p = E.p
        a, b = (v % p for v in readings)
        d = a*self._tangent_scale(reference) % p
        if not d:
            return (None,) if not b else ()
        # Note 101 gives m = d(2P)/d(P) = 2(4-3c^2)/(3c-2)^2.
        m = b*pow(a, -1, p) % p
        A, B, C = (9*m+6) % p, -12*m, 4*m-8
        if A:
            roots = sqrt_mod((B*B-4*A*C) % p, p, all_roots=True)
            cs = [(-B+int(t))*pow(2*A, -1, p) % p for t in roots]
        else:
            cs = [-C*pow(B, -1, p) % p]
        points = []
        for c in cs:
            if (c+2) % p == 0:
                continue
            x = 12*pow((c+2)*d*d, -1, p) % p
            P = (x, -d*x*x*pow(2, -1, p) % p)
            if E.on_curve(P) and self.tangent_labels(P, reference) == (a, b):
                points.append(P)
        return tuple(sorted(points))

    def project(self, state: Pair) -> tuple[int, int]:
        """Read the two sixfold coordinates c of note 101, with c(O) = 1."""
        def reading(E: Curve, P: Point) -> int:
            P = _point(E, P)
            if P is None:
                return 1
            return (1 - 3*E.b*pow(P[1], -2, E.p)) % E.p

        return reading(self.curve, state[0]), reading(self.companion, state[1])

    def add(self, left: Pair, right: Pair) -> Pair:
        """Add two states componentwise."""
        E, F = self.curve, self.companion
        return (E.add(_point(E, left[0]), _point(E, right[0])),
                F.add(_point(F, left[1]), _point(F, right[1])))

    def multipliers(self, step: Eis) -> tuple[int, int]:
        """Point scalars for step on E and its conjugate on F."""
        E, F = self.curve, self.companion
        conjugate = step.conj()
        return ((step.a + step.b*E.glv_lambda()) % E.order,
                (conjugate.a + conjugate.b*F.glv_lambda()) % F.order)

    def act(self, step: Eis, state: Pair, steps: int = 1) -> Pair:
        """Apply a paired power. Negative counts require two invertible actions."""
        E, F = self.curve, self.companion
        s, h = self.multipliers(step)
        P, Y = state
        return (E.mul(pow(s, steps, E.order), _point(E, P)),
                F.mul(pow(h, steps, F.order), _point(F, Y)))


@dataclass(frozen=True)
class PairMotion:
    """Apply a paired CM action followed by a translation. A * B applies B first."""
    pair: CompanionPair
    linear: Eis = ONE
    offset: Pair = (None, None)

    def __post_init__(self):
        # The two actions depend only on residues modulo pi-1 and pi.
        pi = self.pair.curve.pi
        linear = Eis(self.linear) if isinstance(self.linear, int) else self.linear
        object.__setattr__(self, "linear", linear % (pi*(pi-1)))
        P, Y = self.offset
        object.__setattr__(self, "offset", (_point(self.pair.curve, P),
                                           _point(self.pair.companion, Y)))

    def __call__(self, state: Pair) -> Pair:
        return self.pair.add(self.pair.act(self.linear, state), self.offset)

    def __mul__(self, other: PairMotion) -> PairMotion:
        if self.pair is not other.pair:
            raise ValueError("motions must use the same companion pair")
        return PairMotion(self.pair, self.linear * other.linear, self(other.offset))

    def inverse(self) -> PairMotion:
        """Invert both components, rejecting a singular linear action."""
        E = self.pair.curve
        s, h = self.pair.multipliers(self.linear)
        linear = E.pi*pow(s, -1, E.order) + (1-E.pi)*pow(h, -1, E.p)
        return PairMotion(self.pair, linear, self.pair.act(-linear, self.offset))

    def power(self, n: int) -> PairMotion:
        """Compose a signed number of repetitions by binary powering."""
        base = self.inverse() if n < 0 else self
        result = PairMotion(self.pair)
        n = abs(n)
        while n:
            if n & 1:
                result = base * result
            n >>= 1
            if n:
                base = base * base
        return result
