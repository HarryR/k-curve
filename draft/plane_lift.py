"""Additive plane encodings and retained companion memory (note 183)."""
from dataclasses import dataclass

from .jet_cover import JetCover
from .scalar_plane import ScalarPlane


@dataclass(frozen=True)
class PlaneLift:
    """One plane above one curve, using the opposite formal kernel.

    plane.d and all input labels are supplied. No point-to-scalar inverse.
    """
    jets: JetCover
    plane: ScalarPlane

    def __post_init__(self):
        if self.plane.n not in (self.jets.outer.curve.order, self.jets.inner.curve.order):
            raise ValueError("plane order must match one side of the pair")

    @property
    def side(self):
        return 0 if self.plane.n == self.jets.outer.curve.order else 1

    def _ordered(self, a, b):
        return (a,b) if self.side == 0 else (b,a)

    @property
    def components(self):
        return self._ordered(self.jets.outer, self.jets.inner)

    def retain(self, t, memory):
        """Encode (visible residue, independent memory modulo n**level)."""
        source, companion = self.components
        G = self.jets.cover.marks[self.side]
        P = source.curve.mul(t % self.plane.n, G)
        return self._ordered(source.join(P), companion.join(None, memory))

    def encode(self, point, weights=(0,1)):
        """Additive at the chosen level, in adapted coordinates (t,e)."""
        n = self.plane.n
        t = self.plane.project(point)
        a,b = weights
        digit = (a*t+b*point[1]) % n
        return self.retain(t, digit * n**(self.jets.level-1))

    def read(self, state):
        """Return the visible point and memory, rejecting unrelated components."""
        source, companion = self.components
        X,Y = self._ordered(*state)
        P,u = source.split(X)
        R,k = companion.split(Y)
        if u or R is not None:
            raise ValueError("outside this plane's retained subgroup")
        return P,k
