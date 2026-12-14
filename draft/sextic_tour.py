"""Sixfold quotient of a known multiplicative walk. See note 190."""
from dataclasses import dataclass
from math import gcd

from .curve import Curve
from .eisenstein import Eis, W
from .motion import Motion, _point
from .tangent_walk import _order


@dataclass(frozen=True)
class SexticTour:
    """One circuit on the nonidentity quotient, with orientation in powers of -phi."""
    curve: Curve
    multiplier: int
    period: int
    handoff: int

    @classmethod
    def for_step(cls, curve, step, factors=None):
        """Use a supplied scalar or CM command. Optional factors are those of N-1."""
        from sympy import isprime
        n = curve.order
        if n <= 3 or n % 6 != 1 or not isprime(n):
            raise ValueError("expected a split prime group order greater than three")
        a = curve.scalar_ev(step) if isinstance(step,Eis) else step % n
        if not a:
            raise ValueError("the step must permute nonidentity points")
        length = _order(a,n,factors)
        period = length//gcd(length,6)
        unit = pow(a,period,n)
        phase = next(i for i in range(6) if pow(-curve.glv_lambda(),i,n) == unit)
        return cls(curve,a,period,phase)

    @property
    def laps(self):
        return 6//gcd(6,self.handoff)

    @property
    def cycles(self):
        return (self.curve.order-1)//(6*self.period)

    def split(self, steps):
        """Return (position within one lap, orientation exponent), including reverse motion."""
        laps,position = divmod(steps,self.period)
        return position, laps*self.handoff % 6

    def at(self, start, steps):
        """Evaluate a known step count without building an orbit table."""
        P = _point(self.curve,start)
        if P is None:
            raise ValueError("infinity is a separate fixed point")
        position,phase = self.split(steps)
        Q = self.curve.mul(pow(self.multiplier,position,self.curve.order),P)
        return Motion(self.curve,(-W)**phase)(Q)


@dataclass(frozen=True)
class SexticQuotient:
    """Projective invariant r=R/Z for finite points. No orientation register."""
    curve: Curve

    def start(self, point):
        P = _point(self.curve,point)
        if P is None or not all(P):
            raise ValueError("finite point with nonzero coordinates required")
        x,y = P
        return y*y % self.curve.p, pow(x,3,self.curve.p)

    def read(self, state):
        R,Z = state
        return R*pow(Z,-1,self.curve.p) % self.curve.p

    def double(self, state):
        p = self.curve.p
        R,Z = state
        H = (9*Z-8*R)%p
        F = (36*R*Z-27*Z*Z-8*R*R)%p
        return F*F%p, Z*H%p*(H*H%p)%p

    def tau(self, state):
        p = self.curve.p
        R,Z = state
        H,D = (9*Z-8*R)%p, (4*R-3*Z)%p
        return R*(H*H%p)%p, D*(D*D%p)%p

    def H(self, state):
        """H=6+3 omega=omega*(1-omega)^3, whose rotation disappears here."""
        return self.tau(self.tau(self.tau(state)))
