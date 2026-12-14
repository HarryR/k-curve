"""Two Witt coordinates over a supplied scalar plane (note 185)."""
from dataclasses import dataclass
from math import gcd

from .plane_witt import PlaneWitt
from .scalar_plane import ScalarPlane
from .witt_carry import witt_digits


@dataclass(frozen=True)
class FullWittPlane:
    """States (S,E) are residues modulo n**h in the original basis.

    The default slope is the Teichmüller lift of d. An explicit slope
    must reduce to d. Coordinates (U,E) use U=S-slope*E.
    """
    base: PlaneWitt
    slope: int | None = None

    def __post_init__(self):
        d = self.base.plane.d
        slope = self.base.side.teich(d) if self.slope is None else self.slope
        if (slope-d) % self.base.plane.n:
            raise ValueError("slope must lift the supplied plane direction")
        object.__setattr__(self, "slope", slope % self.modulus)

    @property
    def modulus(self):
        return self.base.side.modulus

    def lift(self, point, *, adapted=False):
        """Choose zero higher digits in the original or adapted basis."""
        T = self.base.side.teich
        if adapted:
            return self.raw((T(self.base.plane.project(point)), T(point[1])))
        return T(point[0]), T(point[1])

    def reduce(self, state):
        n = self.base.plane.n
        return state[0] % n, state[1] % n

    def digits(self, state):
        A = self.base.side
        return tuple(witt_digits(A.prime,A.depth,x) for x in state)

    def project(self, state):
        return (state[0]-self.slope*state[1]) % self.modulus

    def adapted(self, state):
        return self.project(state), state[1] % self.modulus

    def raw(self, adapted):
        u,e = adapted
        return (u+self.slope*e) % self.modulus, e % self.modulus

    def forget_visible_tail(self, state):
        """Pass to the one-memory state of note 184."""
        return self.base.split(*self.adapted(state))

    def add(self, left, right):
        return ((left[0]+right[0]) % self.modulus,
                (left[1]+right[1]) % self.modulus)

    def apply(self, state, matrix, offset=(0,0)):
        """Apply a supplied full-precision affine map in the original basis."""
        s,e = state
        (a,b),(c,f) = matrix
        return ((a*s+b*e+offset[0]) % self.modulus,
                (c*s+f*e+offset[1]) % self.modulus)

    def lift_map(self, matrix, offset=(0,0)):
        """Lift a base map in adapted coordinates, then return to the raw basis."""
        M,B = self.base.plane.adapted(matrix,offset)
        T = self.base.side.teich
        lifted = tuple(tuple(T(x) for x in row) for row in M)
        return ScalarPlane(self.modulus,-self.slope).adapted(lifted,tuple(map(T,B)))

    def descend(self, matrix, offset=(0,0)):
        """Full-precision quotient map, or None when fibres are mixed."""
        return ScalarPlane(self.modulus,self.slope).descend(matrix,offset)

    def compare_projections(self, other, visible, other_visible):
        """Constraint (residue, modulus) on E from two readings of one raw state.

        Return None for incompatible readings. A modulus of one gives no
        information. Both readings must have been retained in the same basis.
        """
        if self.base.side != other.base.side:
            raise ValueError("need the same Witt ring and orientation")
        difference = other.slope-self.slope
        gap = visible-other_visible
        g = gcd(difference,self.modulus)
        if gap % g:
            return None
        m = self.modulus//g
        if m == 1:
            return 0,1
        return (gap//g)*pow(difference//g,-1,m) % m,m
