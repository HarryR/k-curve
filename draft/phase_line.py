"""Exact turns for the two scalar clocks and their common geodesic (note 192)."""
from dataclasses import dataclass
from fractions import Fraction
from math import gcd


@dataclass(frozen=True)
class PhaseLine:
    """Outer order q, inner order p. Turns are rational modulo one."""
    q: int
    p: int

    def __post_init__(self):
        if min(self.q,self.p) <= 1 or gcd(self.q,self.p) != 1:
            raise ValueError("two coprime orders greater than one required")

    @property
    def dual(self):
        """Integers a,b satisfying a*p+b*q=1, with centered a."""
        a = pow(self.p,-1,self.q)
        if 2*a > self.q:
            a -= self.q
        return a,(1-a*self.p)//self.q

    def coordinates(self, outer, inner):
        """Return along-line phase and transverse phase, in turns."""
        a,b = self.dual
        x,y = Fraction(outer),Fraction(inner)
        return (a*x+b*y)%1, (self.p*y-self.q*x)%1

    def turns(self, along, transverse=0):
        """Return outer and inner turns from the unimodular coordinates."""
        a,b = self.dual
        t,v = Fraction(along),Fraction(transverse)
        return (self.p*t-b*v)%1, (self.q*t+a*v)%1

    def tick(self, t):
        return self.turns(Fraction(t,self.q*self.p))

    def square_unit(self, t):
        """Embed a supplied additive tick into the principal units modulo (qp)^2."""
        m = self.p*self.q
        return 1+m*(t%m)
