"""Affine descent with a supplied fibre direction, and coordinate anchors (note 182)."""
from dataclasses import dataclass
from fractions import Fraction
from itertools import permutations

from .eisenstein import UNITS


@dataclass(frozen=True)
class ScalarPlane:
    """Project (s,e) to t=s-d*e modulo n (also valid for prime powers)."""
    n: int
    d: int

    def project(self, point):
        s,e = point
        return (s-self.d*e) % self.n

    def adapted(self, matrix, offset=(0,0)):
        """Express the affine map in (t,e) coordinates, including its offset."""
        (a,b),(c,f) = matrix
        n,d = self.n,self.d
        scale = (a-d*c) % n
        leak = (scale*d+b-d*f) % n
        return ((scale,leak),(c % n,(c*d+f) % n)), (self.project(offset),offset[1] % n)

    def descend(self, matrix, offset=(0,0)):
        """Return (scale, shift) on the quotient or None if it depends on e."""
        ((scale,leak),_), (shift,_) = self.adapted(matrix,offset)
        return None if leak else (scale,shift)


def exceptional_anchors():
    """Exact third offsets r for x³ observations at shifts 0,A,rA over Q(omega)."""
    ratios = set()
    for u,v,w in permutations(UNITS[1:],3):
        numerator = (v-1)*(w-u)
        denominator = (u-v)*(1-w)
        z = numerator*denominator.conj()
        if z.b:
            raise ArithmeticError("expected rational cross-ratio")
        ratios.add(Fraction(z.a,denominator.norm()))
    return frozenset(ratios)


def separating_anchor(n):
    """A third offset for prime order n > 3, or None if no triple works."""
    bad = {0,1}
    for r in exceptional_anchors():
        bad.add(r.numerator*pow(r.denominator,-1,n) % n)
    return next((i for i in range(2,min(n,len(bad)+1)) if i not in bad),None)
