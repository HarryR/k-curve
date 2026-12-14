"""Teichmüller sections of Fr-1 and their base-point carries (note 161)."""
from dataclasses import dataclass

from .cm_lift import CMLift
from .curve import Curve
from .eisenstein import Eis


@dataclass(frozen=True)
class LiftCarry:
    """One side in its own CM orientation. Conjugate paired commands on F."""
    curve: Curve

    @property
    def order(self):
        return self.curve.order

    def teich(self, a):
        m = self.order
        return pow(a, m, m*m)

    def _kernel(self, difference):
        """Convert a multiple of m to units of Fr-1."""
        m = self.order
        _, rem = divmod(difference, m)
        if rem:
            raise ValueError("difference does not lie in the kernel")
        lift = CMLift(self.curve)
        step = lift.residues(self.curve.pi-1)[0]
        return difference//m * pow(step//m, -1, m) % m

    def coefficient(self, a, b):
        """C([a]P,[b]P) = [coefficient(a,b)]P for every base P."""
        return self._kernel(self.teich(a)+self.teich(b)-self.teich(a+b))

    def carry(self, P, a, b):
        return self.curve.mul(self.coefficient(a, b), P)

    def defect(self, alpha: Eis):
        """Coefficient of alpha S(P) - S(alpha P), including nonunits."""
        x = CMLift(self.curve).residues(alpha)[0]
        return self._kernel(x-self.teich(x))

    def normalize(self, X, P, Q):
        """Toy only. Given any Fr(Q)-Q=P, average coordinate choices over units.

        Uses no generator labels. The extension field and coefficient order
        fix a convention. Requires (m-1)*m fibre visits.
        """
        if X.base is not self.curve or X.add(X.frobenius(Q), X.mul(-1, Q)) != X.embed(P):
            raise ValueError("expected a lift above P on this curve")
        if P is None:
            return None
        m = self.order
        total = None
        for a in range(1, m):
            V = X.mul(a, Q)
            step = X.embed(self.curve.mul(a, P))
            best = V
            for _ in range(1, m):
                V = X.add(V, step)
                if (V[0].c, V[1].c) < (best[0].c, best[1].c):
                    best = V
            total = X.add(total, X.mul(pow(self.teich(a), -1, m*m), best))
        return X.mul(pow(m-1, -1, m*m), total)
