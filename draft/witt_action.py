"""GL2 over Z/N^h in the adapted coordinates (U,E) of note 185."""
from dataclasses import dataclass
from math import gcd

from .full_witt_plane import FullWittPlane

Matrix = tuple[tuple[int, int], tuple[int, int]]


@dataclass(frozen=True)
class WittAction:
    """Acts on columns. A * B applies B first. The plane fixes the basis."""
    plane: FullWittPlane
    matrix: Matrix = ((1,0),(0,1))

    def __post_init__(self):
        m = self.plane.modulus
        (a,b),(c,d) = self.matrix
        if gcd(a*d-b*c,m) != 1:
            raise ValueError("the determinant must be a unit")
        object.__setattr__(self, "matrix", ((a%m,b%m),(c%m,d%m)))

    @property
    def determinant(self):
        (a,b),(c,d) = self.matrix
        return (a*d-b*c) % self.plane.modulus

    @property
    def hidden_modulus(self):
        """Precision of E given U before and after this action. One means none."""
        m = self.plane.modulus
        return m // gcd(self.matrix[0][1],m)

    @property
    def descends(self):
        return self.matrix[0][1] == 0

    @classmethod
    def shear(cls, plane, step=1):
        return cls(plane, ((1,0),(step,1)))

    def __call__(self, adapted):
        return self.plane.apply(adapted,self.matrix)

    def apply_raw(self, state):
        return self.plane.raw(self(self.plane.adapted(state)))

    def inverse(self):
        (a,b),(c,d) = self.matrix
        u = pow(self.determinant,-1,self.plane.modulus)
        return WittAction(self.plane,((d*u,-b*u),(-c*u,a*u)))

    def __mul__(self, other):
        if not isinstance(other,WittAction):
            return NotImplemented
        if self.plane != other.plane:
            raise ValueError("use a common plane and basis")
        (a,b),(c,d) = self.matrix
        (e,f),(g,h) = other.matrix
        return WittAction(self.plane,((a*e+b*g,a*f+b*h),(c*e+d*g,c*f+d*h)))

    def __pow__(self, steps):
        factor = self if steps >= 0 else self.inverse()
        steps = abs(steps)
        result = WittAction(self.plane)
        while steps:
            if steps & 1:
                result = result*factor
            steps >>= 1
            if steps:
                factor = factor*factor
        return result

    def transport_row(self, row=(1,0)):
        """Move a linear observation with its state, preserving its reading."""
        (a,b),(c,d) = self.inverse().matrix
        x,y = row
        m = self.plane.modulus
        return (x*a+y*c)%m, (x*b+y*d)%m
