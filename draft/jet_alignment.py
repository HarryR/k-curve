"""Align lifts by requiring two affine-equivalent routes to agree (note 191)."""
from dataclasses import dataclass
from math import gcd

from .affine_jet import AffineJet
from .eisenstein import Eis, ONE, W
from .sextic_tour import SexticTour


@dataclass(frozen=True)
class JetAlignment:
    """Compare an integer multiple with an Eisenstein action on a fixed model."""
    jet: AffineJet
    scalar: int
    command: Eis

    def __post_init__(self):
        E = self.jet.curve
        if (self.scalar-E.scalar_ev(self.command)) % E.order:
            raise ValueError("routes must agree on the affine group")

    @classmethod
    def from_tour(cls, jet: AffineJet, tour: SexticTour):
        """Use the specified integer multiplier throughout one quotient lap."""
        if jet.curve is not tour.curve:
            raise ValueError("expected the same curve context")
        m = jet.curve.order*jet.kernel_order
        return cls(jet,pow(tour.multiplier,tour.period,m),(-W)**tour.handoff)

    @classmethod
    def from_order(cls, jet: AffineJet):
        """Compare [1+N] and identity. No factorization or tour required."""
        return cls(jet,1+jet.curve.order,ONE)

    @property
    def gap(self):
        J = self.jet
        turning = self.command.a+self.command.b*J.teich(J.curve.beta)
        return (self.scalar-turning) % J.kernel_order

    @property
    def survivors(self):
        """Number of lifts per affine point on which these routes coincide."""
        return gcd(self.gap,self.jet.kernel_order)

    def discrepancy(self, X):
        """Formal parameter of the first image minus the second."""
        J = self.jet
        J.lower(X)
        delta = J.add(J.multiple(self.scalar,X),J.multiple(-1,J.act(self.command,X)))
        if J.lower(delta) is not None:
            raise ArithmeticError("route difference outside the formal kernel")
        return 0 if delta is None else delta.t

    def align(self, X):
        """Return (canonical lift, removed kernel digit) when the routes are rigid."""
        if self.survivors != 1:
            raise ValueError("ambiguous lift: use a pair of routes with unit gap")
        m = self.jet.kernel_order
        t = self.discrepancy(X)*pow(self.gap,-1,m) % m
        return self.jet.shift(X,-t),t

    def relative(self, X, Y):
        """Return the aligned displacement Y-X and the discarded relative digit."""
        return self.align(self.jet.add(Y,self.jet.multiple(-1,X)))
