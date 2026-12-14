"""Witt sections of a supplied scalar plane and their carries (note 184)."""
from dataclasses import dataclass

from .frobenius_phase import FrobeniusPhase
from .scalar_plane import ScalarPlane


@dataclass(frozen=True)
class PlaneWitt:
    """Use raw Witt tail units, one prime and one depth at a time.

    Points are (s,e). A state (s,e,k) stores T(e) + n*k in the
    companion kernel, with visible label t = s - d*e.
    """
    plane: ScalarPlane
    side: FrobeniusPhase

    def __post_init__(self):
        if self.side.prime != self.plane.n or self.side.depth < 2:
            raise ValueError("need the same prime and at least two digits")

    @property
    def modulus(self):
        return self.side.modulus // self.plane.n

    def carry(self, a, b):
        T = self.side.teich
        return (T(a)+T(b)-T(a+b)) // self.plane.n % self.modulus

    def section_shift(self, a):
        """Change from the least nonnegative section to the Witt section."""
        n = self.plane.n
        return (self.side.teich(a)-a % n)//n

    def defect(self, point):
        """Project lifted coordinates minus lift after projection, divided by n."""
        s,e = point
        T = self.side.teich
        gap = T(s)-T(self.plane.d)*T(e)-T(self.plane.project(point))
        return gap // self.plane.n % self.modulus

    def add(self, left, right):
        s,e,k = left
        r,f,j = right
        n = self.plane.n
        return (s+r)%n, (e+f)%n, (k+j+self.carry(e,f))%self.modulus

    def split(self, t, memory):
        n = self.plane.n
        e = memory % n
        k = (memory-self.side.teich(e))//n % self.modulus
        return (t+self.plane.d*e)%n, e, k

    def join(self, state):
        s,e,k = state
        memory = (self.side.teich(e)+self.plane.n*k)%self.side.modulus
        return self.plane.project((s,e)), memory

    def act(self, multiplier, state):
        """Simultaneous scaling by a supplied integer representative."""
        t,w = self.join(state)
        return self.split(multiplier*t, multiplier*w)

    def additive_descent_lifts(self, matrix):
        """Can a descending linear map lift additively to (t, memory)?"""
        ((_,b),(g,_)),_ = self.plane.adapted(matrix)
        return b == g == 0
