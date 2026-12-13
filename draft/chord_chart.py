"""Möbius chart between a chord through Q=2H and the x-coordinate of P+H."""
from __future__ import annotations

from dataclasses import dataclass, field

from .base import Point
from .cell import LatticeAction
from .chord import Affine
from .chord_frame import ChordState
from .curve import Curve
from .eisenstein import Eis, ONE, ZERO
from .navigation import Move
from .topograph import Topograph2D

Projective = int | None  # None is the point at infinity on the projective line.


def _half(curve: Curve, Q: Affine) -> Affine:
    if curve.order % 2:
        return curve.mul((curve.order + 1) // 2, Q)

    # The duplication formula at x(H)=h gives h^4-4a h^3-8B h-4aB=0.
    from sympy.ntheory import sqrt_mod
    from sympy.polys.domains import ZZ
    from sympy.polys.galoistools import gf_factor
    p, B, a = curve.p, curve.b, Q[0]
    coefficients = (1, -4*a, 0, -8*B, -4*a*B)
    _, factors = gf_factor([x % p for x in coefficients], p, ZZ)
    for h in sorted(int(-f[1] % p) for f, _ in factors if len(f) == 2):
        for k in sqrt_mod(h**3 + B, p, all_roots=True):
            H = (h, int(k))
            if curve.add(H, H) == Q:
                return H
    raise ValueError("anchor has no rational half on this curve")


@dataclass(frozen=True)
class ChordChart:
    """Choose a rational half H and center the branch exchange at U=P+H.

    Use None for a vertical chord or an infinite abscissa. The field maps
    work on all of P^1. Only a slope coming from a rational intersection
    admits a ChordState.
    """

    curve: Curve
    Q: Affine
    H: Affine
    tangent: int = field(init=False)

    @classmethod
    def at(cls, curve: Curve, Q: Affine) -> ChordChart:
        """Use the unique half at odd order, otherwise the least rational (h,k)."""
        if Q is None or not curve.on_curve(Q):
            raise ValueError("expected an affine anchor on the curve")
        return cls(curve, Q, _half(curve, Q))

    def __post_init__(self):
        E = self.curve
        if (self.Q is None or self.H is None or not E.on_curve(self.H)
                or not E.on_curve(self.Q) or E.add(self.H, self.H) != self.Q):
            raise ValueError("need affine points with 2H = Q")
        h, k = self.H
        object.__setattr__(self, "tangent", 3*h*h * pow(2*k, -1, E.p) % E.p)

    def to_x(self, slope: Projective) -> Projective:
        """Chord slope m -> x(P+H)."""
        h, k = self.H
        p = self.curve.p
        if slope is None:
            return h
        den = (slope + self.tangent) % p
        return (h - 2*k*pow(den, -1, p)) % p if den else None

    def to_slope(self, x: Projective) -> Projective:
        """Centered abscissa X -> chord slope m."""
        h, k = self.H
        p = self.curve.p
        if x is None:
            return -self.tangent % p
        den = (x - h) % p
        return (-self.tangent - 2*k*pow(den, -1, p)) % p if den else None

    def topograph(self, slope: Projective) -> Topograph2D | None:
        """The centered x-only node, absent at U=O."""
        x = self.to_x(slope)
        return None if x is None else Topograph2D.from_x(self.curve, x)

    def lattice_action(self) -> LatticeAction | None:
        """Lift X -> m on homogeneous columns modulo pi, if the determinant permits.

        This acts on the projective coordinate [X:1], not on the point pair.
        All cube roots of unity are squares, so only +/-1 are needed to
        represent the square classes of reductions of Eisenstein units.
        """
        from sympy.ntheory import sqrt_mod

        E = self.curve
        h, k = self.H
        for sign in (1, -1):
            root = sqrt_mod(sign*2*k, E.p)
            if root is not None:
                break
        else:
            return None

        def shift(n):
            return Move(ONE, E.lift(n), ZERO, ONE)

        # The middle three shears reduce to [[0,s],[-1/s,0]].
        s = int(root)
        lower = Move(ONE, ZERO, E.lift(-pow(s, -1, E.p)), ONE)
        invert = shift(s) * lower * shift(s)
        unit = Move(Eis(sign), ZERO, ZERO, ONE)
        return LatticeAction.from_move(shift(-self.tangent) * unit * invert * shift(-h))

    def centered(self, state: ChordState) -> Point:
        """Recover U=(X,Y) using the signed difference of the two roots."""
        h, k = self.H
        p = self.curve.p
        if state.slope is None:
            return self.H if state.branch else (h, -k % p)
        d, other = state._roots(self.curve, self.Q)
        x = self.to_x(state.slope)
        if x is None:
            return None
        return x, (d-other)*(x-h)**2 * pow(4*k, -1, p) % p

    def state(self, U: Point) -> ChordState:
        """Encode the oriented centered point without translating it back."""
        if not self.curve.on_curve(U):
            raise ValueError("centered point is off the curve")
        if U is None:
            return ChordState(self.to_slope(None), 0)
        x, y = U
        h, k = self.H
        p = self.curve.p
        m = self.to_slope(x)
        if m is None:
            return ChordState(None, int(y == k))
        difference = 4*k*y*pow(x-h, -2, p)
        d = (m*m - 3*self.Q[0] + difference) * ((p+1)//2) % p
        return ChordState.at_root(self.curve, self.Q, m, d)

    def next_x(self, previous: Projective, current: Projective) -> Projective:
        """Differential addition from x(U-Q), x(U). Assumes a consistent pair."""
        a, b = self.Q
        p = self.curve.p
        if current is None:
            return a
        if current == a:
            # U = +/-Q. One neighbor is O, the other has x(2Q).
            if previous is not None or b == 0:
                return None
            return ((3*a*a*pow(2*b, -1, p))**2 - 2*a) % p
        if previous is None:
            raise ValueError("an infinite previous abscissa requires current x(Q)")
        x = current
        return (2*(x*a*(x+a) + 2*self.curve.b)*pow(x-a, -2, p) - previous) % p

    def next_slope(self, previous: Projective, current: Projective) -> Projective:
        """Advance two consecutive slopes, including the vertical transitions."""
        return self.to_slope(self.next_x(self.to_x(previous), self.to_x(current)))

    def from_slopes(self, previous: Projective, current: Projective) -> Point:
        """Decode centered U from consecutive slopes without square roots (2Q != O)."""
        a, b = self.Q
        p = self.curve.p
        if not b:
            raise ValueError("consecutive slopes cannot orient an order-two walk")
        before, x = self.to_x(previous), self.to_x(current)
        after = self.next_x(before, x)
        if x is None:
            if before != a:
                raise ValueError("inconsistent slopes at centered infinity")
            return None
        if x == a:
            if before is not None and before != self.next_x(None, a):
                raise ValueError("inconsistent slopes at x(Q)")
            return self.Q if before is None else (a, -b % p)
        # x(U-Q) - x(U+Q) = 4bY / (X-a)^2.
        y = (before-after)*(x-a)**2 * pow(4*b, -1, p) % p
        if not self.curve.on_curve((x, y)):
            raise ValueError("inconsistent consecutive slopes")
        return x, y
