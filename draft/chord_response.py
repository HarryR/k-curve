"""Response of a chord through a fixed finite anchor (note 178)."""
from dataclasses import dataclass

from .chord import Chord


@dataclass(frozen=True)
class ChordResponse:
    """Taylor coefficients in the invariant parameter at the moving endpoint."""
    reciprocal: bool
    value: int
    linear: int
    quadratic: int

    @classmethod
    def at(cls, curve, P, Q):
        if P is None or Q is None:
            raise ValueError("two finite points required")
        chord = Chord.through(curve, P, Q)
        if chord.slope is None:
            # Use dx/dy as line coordinate for a vertical chord.
            return cls(True, 0, 1, 0)
        x, y = P
        u, v = chord.third
        return cls(False, chord.slope, (x-u) % curve.p, (y+v) % curve.p)

    def endpoint(self, curve, Q):
        """Recover the moving endpoint from the line and its signed derivative."""
        p = curve.p
        if self.reciprocal:
            return Q[0], -Q[1] % p
        x = (self.value**2-Q[0]+self.linear)*pow(2, -1, p) % p
        return x, (Q[1]+self.value*(x-Q[0])) % p
