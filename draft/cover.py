"""Build a marked pair of j=0 curves from a common Eisenstein period (note 123)."""
from __future__ import annotations

from dataclasses import dataclass
from math import isqrt

from .base import Point
from .companion import CompanionPair, Pair, PairMotion, Turns
from .curve import Curve, _j0_order_from_primary, _sextic_nonresidue, frobenius_from_orders
from .eisenstein import Eis, ONE, UNITS, W, ZERO
from .motion import Endpoint, _point
from .orders import OrderFactors
from .parameters import CURVES


def _split(period: Eis) -> Eis:
    """Solve pi*(pi-1) = period, choosing the root with positive omega limb."""
    d = 4*period + 1
    # For d = s^2, 2*N(s)-Tr(d) = 3*s.b^2 and d.b = Tr(s)*s.b.
    norm = isqrt(d.norm())
    if norm*norm != d.norm():
        raise ValueError("1 + 4*period must be an Eisenstein square")
    b = isqrt((2*norm-d.trace())//3)
    if b and b % 2 == 0:
        pi = Eis((d.b//b+b+2)//4, b//2)
        if pi*(pi-1) == period:
            return pi
    raise ValueError("expected an oriented period pi*(pi-1) with nonreal pi")


def _model(pi: Eis, constant: int | None) -> Curve:
    """Choose among the six twist classes, or verify the specified model."""
    p, order = pi.norm(), (pi-1).norm()
    primary = pi.primary_associate()
    if constant is None:
        g = _sextic_nonresidue(p)
        candidates = [pow(g, i, p) for i in range(6)]
    else:
        candidates = [constant % p]
    for b in candidates:
        if b and _j0_order_from_primary(primary, b) == order:
            return Curve(p, b, order)
    raise ValueError(f"no matching j=0 model over {p} of order {order} among the candidates")


def _mark(curve: Curve, supplied: Endpoint) -> tuple[int, int]:
    if supplied is not None:
        point = _point(curve, supplied)
        if point is None:
            raise ValueError("the mark must be affine")
        return point
    from sympy import sqrt_mod

    for x in range(curve.p):
        y = sqrt_mod((x**3+curve.b) % curve.p, curve.p)
        if y is not None:
            return x, int(y)
    raise ValueError("no affine mark found")


@dataclass(frozen=True)
class PointTransfer:
    """Target point, shared lift and shift for the reverse transfer."""

    point: Point
    address: Eis
    return_shift: Eis


@dataclass(frozen=True)
class CoverRoute:
    """Signed counts of (1, 1) and (1, -1) translations on the marked pair."""

    direct: int
    reflected: int

    @property
    def lifts(self) -> tuple[int, int]:
        """Integer displacements before reducing by the two curve orders."""
        return self.direct + self.reflected, self.direct - self.reflected

    @property
    def length(self) -> int:
        return abs(self.direct) + abs(self.reflected)


@dataclass(frozen=True)
class CoverScalar:
    """A common tick and its centered decompositions in the same orientation."""

    tick: int
    labels: tuple[int, int]
    outer: Eis
    inner: Eis
    common: Eis
    carry: Eis


@dataclass(frozen=True)
class CoverState:
    """Coordinates of note 125. The actual inner label is center + offset mod p."""

    center: int
    branch: Eis = ZERO
    offset: int = 0

    def centered(self) -> CoverState:
        """Choose the nearest partner, discarding accumulated inner displacement."""
        return CoverState(self.center, self.branch)


class EisensteinCover:
    """The address z is the state. Choose two nonzero images of 1 at construction."""

    def __init__(self, period: Eis, *, constants: tuple[int, int] | None = None,
                 marks: Pair | None = None):
        from sympy import isprime

        pi = _split(period)
        rho = pi-1
        p, n = pi.norm(), rho.norm()
        if p == n or any(q <= 3 or q % 6 != 1 or not isprime(q) for q in (p, n)):
            raise ValueError("the two period norms must be distinct split primes above 3")
        b, c = (None, None) if constants is None else constants
        E, F = _model(pi, b), _model(-rho.conj(), c)
        if marks is not None and (marks[0] is None or marks[1] is None):
            raise ValueError("both marks must be nonzero")
        R, S = (None, None) if marks is None else marks
        self.marks = (_mark(E, R), _mark(F, S))
        self.pair = CompanionPair(E, F, self.marks[1])
        self.period, self.pi, self.rho = period, pi, rho

    @classmethod
    def from_pi(cls, pi: Eis, **kwargs) -> EisensteinCover:
        """Start with adjacent sites pi-1 and pi in the toolkit's orientation."""
        if pi.b <= 0:
            raise ValueError("pi must have positive omega coefficient")
        return cls(pi*(pi-1), **kwargs)

    @classmethod
    def from_primes(cls, p: int, q: int, **kwargs) -> EisensteinCover:
        """Recover the lattice from outer field p and order q. Marks are choices."""
        return cls.from_pi(frobenius_from_orders(p, q), **kwargs)

    @classmethod
    def named(cls, name: str) -> EisensteinCover:
        """Named outer model and generator with the companion used in note 129."""
        E = Curve.named(name)
        F = CURVES[name]["companion"]
        cover = cls.from_pi(E.pi, constants=(E.b, F["b"]),
                            marks=(E.generator().xy(), (F["Gx"], F["Gy"])))
        cover.pair.curve.name = name
        return cover

    @property
    def order_factors(self) -> OrderFactors:
        return self.pair.order_factors

    def labels(self, z: Eis) -> tuple[int, int]:
        """The two point labels in the chosen marks."""
        return self.pair.difference_labels(z)

    def swapped(self) -> EisensteinCover:
        """Reverse the marked pair. Address z becomes z.conj() (note 206)."""
        E, F = self.pair.curve, self.pair.companion
        other = EisensteinCover(self.period.conj(), constants=(F.b, E.b),
                                 marks=self.marks[::-1])
        other.pair.curve.name, other.pair.companion.name = F.name, E.name
        return other

    def join(self, k: int, a: int) -> Eis:
        """Recombine supplied labels into the centered common address."""
        return self.pair.difference_address(k, a)

    @property
    def modulus(self) -> int:
        """Order of the pair of marks under simultaneous addition."""
        return self.period.norm()

    def scalar_tick(self, k: int, a: int) -> int:
        """Integer modulo N*p for supplied outer and inner scalar labels."""
        E = self.pair.curve
        return (a + E.p*pow(E.p, -1, E.order)*(k-a)) % self.modulus

    def scalar_parts(self, tick: int) -> CoverScalar:
        """Decompose a known tick on both curves and the common lattice (note 141).

        Conjugate inner for the companion curve's own GLV basis. The carry
        is the lattice shift removed when combining the two short addresses.
        """
        E = self.pair.curve
        t = tick % self.modulus
        k, a = t % E.order, t % E.p
        outer, inner = Eis(k) % self.rho, Eis(a) % self.pi
        raw = self.pi*outer - self.rho*inner
        carry = raw.round_div(self.period)
        return CoverScalar(t, (k, a), outer, inner, raw-self.period*carry, carry)

    @property
    def reflection(self) -> Eis:
        """Canonical involution with labels (+1, -1), independent of the walk."""
        return 2*self.pi - 1

    def shortest_route(self, k: int, a: int) -> CoverRoute:
        """Shortest signed route to supplied labels using both translations (note 142)."""
        E = self.pair.curve
        N, p = E.order, E.p
        k, a = k % N, a % p
        # For each parity, choose the closest lift of each residue to zero.
        # The two displacements must have equal parity to give integral counts.
        if (k-a) % 2:
            choices = ((k, a-p), (k-N, a))
        else:
            choices = ((k, a), (k-N, a-p))
        x, y = min(choices, key=lambda xy: max(abs(xy[0]), abs(xy[1])))
        return CoverRoute((x+y)//2, (x-y)//2)

    def reachable_lifts(self, k: int, radius: int) -> int:
        """Number of inner labels above k within this many signed translations."""
        if radius < 0:
            raise ValueError("radius must be nonnegative")
        E = self.pair.curve
        d = min(k % E.order, -k % E.order)
        if radius < d:
            return 0
        if radius < E.order-d:
            # Only one outer parity is available. Its inner values step by two.
            return min(E.p, radius + int((radius-d) % 2 == 0))
        return min(E.p, 2*radius + 1)

    def branches(self, center: int) -> tuple[Eis, ...]:
        """All outer lifts above a nearest inner label, in the original axes."""
        v = self.pair.curve.lift(center)
        return tuple(u for u in (ZERO, *UNITS)
                     if (v+self.pi*u) % self.rho == v+self.pi*u)

    def _outer_address(self, state: CoverState) -> Eis:
        E = self.pair.curve
        if not (0 <= state.center < E.p and 0 <= state.offset < E.p):
            raise ValueError("inner labels must be canonical residues")
        z = E.lift(state.center) + self.pi*state.branch
        if z % self.rho != z:
            raise ValueError("branch does not lie in the outer cell")
        return z

    def _state(self, z: Eis, offset: int) -> CoverState:
        """z is already centered modulo rho."""
        E = self.pair.curve
        return CoverState(E.ev(z), z.round_div(self.pi), offset % E.p)

    def split(self, z: Eis) -> CoverState:
        """Separate the nearest inner label, geometric branch and inner offset."""
        q = z.round_div(self.rho)
        return self._state(z-self.rho*q, -self.pair.curve.ev(q))

    def address(self, state: CoverState) -> Eis:
        """Recombine a split state without losing the original inner sum."""
        return (self._outer_address(state)-self.rho*state.offset) % self.period

    def add(self, left: CoverState, right: CoverState) -> tuple[CoverState, Eis]:
        """Add on the common cover and return the outer cell crossing q.

        The center gains q modulo pi and the offset loses it. Taking centered()
        on the result gives the group law on the lifted inner grid.
        """
        total = self._outer_address(left) + self._outer_address(right)
        q = total.round_div(self.rho)
        offset = left.offset + right.offset - self.pair.curve.ev(q)
        return self._state(total-self.rho*q, offset), q

    def points(self, z: Eis) -> Pair:
        """Project the shared address directly onto both marked curves."""
        return self.pair.act(z, self.marks)

    def to_inner(self, address: Eis, *, shift: Eis = ZERO) -> PointTransfer:
        """Project from an outer address, with no point index or point search."""
        z = address % self.rho + self.rho*shift
        point = self.pair.companion.mul(self.pair.curve.ev(z), self.marks[1])
        return PointTransfer(point, z, z.round_div(self.pi))

    def to_outer(self, address: Eis, *, shift: Eis = ZERO) -> PointTransfer:
        """Project from an inner address, optionally restoring the saved sheet."""
        z = address % self.pi + self.pi*shift
        point = self.pair.curve.mul(self.pair.curve.scalar_ev(z), self.marks[0])
        return PointTransfer(point, z, z.round_div(self.rho))

    def phases(self, z: Eis) -> tuple[Turns, Turns, Turns]:
        """Exact turns of the common, source and companion tori in that order."""
        k, a = self.labels(z)
        return (self.pair.difference_turns(z), self.pair.source_turns(k),
                self.pair.companion_turns(a))

    def move(self, z: Eis, linear: Eis = ONE, offset: Eis = ZERO) -> Eis:
        """Advance the shared state, reducing only modulo the common period."""
        return (linear*z+offset) % self.period

    def motion(self, linear: Eis = ONE, offset: Eis = ZERO) -> PairMotion:
        """The corresponding paired action on the two curve images."""
        return PairMotion(self.pair, linear, self.points(offset))


class SeededWalk:
    """One deterministic family with two outer steps per doubling (note 128).

    A seed is a family parameter. Reject inadmissible seeds without trying
    other values, curve constants or generator coordinates.
    """

    def __init__(self, seed: int):
        if type(seed) is not int or seed < 3 or seed % 2 == 0 or seed % 7 not in (3, 4):
            raise ValueError("expected an odd integer seed >= 3 congruent to 3 or 4 modulo 7")
        self.seed = seed
        direction = ONE-W**2
        self.step = seed*direction
        rho = (self.step**2-2) / (ONE-direction**2)
        n = rho.norm()
        # H^2 = -3*seed^2*omega^2 = 2 mod rho, so 2*lambda = -3*seed^2.
        lam = (n-3*seed**2)//2
        # Fix x=1 on both models. The ordinates determine both twist constants.
        y = seed-1
        v = (seed+1)*lam % n
        cover = EisensteinCover(rho*(rho+1), constants=(y*y-1, v*v-1),
                                marks=((1, y), (1, v)))
        # Choose the source mark so that [seed]R is the prescribed point.
        E = cover.pair.curve
        R = E.mul(pow(seed, -1, n), cover.marks[0])
        cover.marks = (R, cover.marks[1])
        self.cover = cover

    @classmethod
    def from_primes(cls, p: int, q: int) -> SeededWalk:
        """Invert the note 128 family, with p the outer field and q its order."""
        if type(p) is not int or type(q) is not int or not 3 < p < q:
            raise ValueError("the seeded family requires integers 3 < p < q")
        # q-p = 5f+3 and 7f = 3u^2-6. The gap leaves at most one positive u.
        square, remainder = divmod(7*(q-p)+9, 15)
        u = isqrt(square)
        if remainder or u*u != square:
            raise ValueError("prime gap does not give an integral seed")
        # The gap alone cannot distinguish a common translation of both inputs.
        f = (q-p-3)//5
        if 7*f*f+5*f+1 != p:
            raise ValueError("prime sizes do not match the seed implied by the gap")
        return cls(u)  # Recheck prime norms, twist orders and the mark conventions.

    def address(self, steps: int) -> Eis:
        """Common address after a supplied number of steps, starting at 1."""
        if type(steps) is not int or steps < 0:
            raise ValueError("steps must be a nonnegative integer")
        return pow(self.step, steps, self.cover.period)
