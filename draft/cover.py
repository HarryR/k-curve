"""Build a marked pair of j=0 curves from a common Eisenstein period (note 123)."""
from __future__ import annotations

from dataclasses import dataclass
from math import isqrt

from .companion import CompanionPair, Pair, PairMotion, Turns
from .curve import Curve, _sextic_nonresidue
from .eisenstein import Eis, ONE, UNITS, ZERO
from .motion import Endpoint, _point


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


def _model(p: int, order: int, constant: int | None) -> Curve:
    """Choose among the six twist classes, or verify the specified model."""
    if constant is None:
        g = _sextic_nonresidue(p)
        candidates = [pow(g, i, p) for i in range(6)]
    else:
        candidates = [constant % p]
    for b in candidates:
        if b:
            curve = Curve.j0(p, b)
            if curve.order == order:
                return curve
    raise ValueError(f"no matching j=0 model over {p} of order {order} among the candidates")


def _mark(curve: Curve, supplied: Endpoint) -> tuple[int, int]:
    from sympy import sqrt_mod

    if supplied is not None:
        point = _point(curve, supplied)
        if point is None:
            raise ValueError("the mark must be affine")
        return point
    for x in range(curve.p):
        y = sqrt_mod((x**3+curve.b) % curve.p, curve.p)
        if y is not None:
            return x, int(y)
    raise ValueError("no affine mark found")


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
        E, F = _model(p, n, b), _model(n, p, c)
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

    def labels(self, z: Eis) -> tuple[int, int]:
        """The two point labels in the chosen marks."""
        return self.pair.difference_labels(z)

    def join(self, k: int, a: int) -> Eis:
        """Recombine supplied labels into the centered common address."""
        return self.pair.difference_address(k, a)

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
