"""First CM lift of a supplied paired endomorphism. See note 160."""
from dataclasses import dataclass

from .curve import Curve
from .eisenstein import Eis
from .norm_one import Rotation


@dataclass(frozen=True)
class CMLift:
    """Outer alpha and inner conjugate(alpha), in the common orientation.

    split returns ((outer, inner), (outer Frobenius steps, inner Frobenius steps)).
    Coordinates refer to the two prime-square torsion modules, not base points.
    """
    curve: Curve

    @property
    def period(self):
        return self.curve.pi*(self.curve.pi-1)

    def _sides(self):
        E = self.curve
        L = self.period
        for prime, r in ((E.order, E.glv_lambda()), (E.p, E.beta)):
            root = (r-(r*r+r+1)*pow(2*r+1, -1, prime)) % (prime*prime)
            step = (L.a+L.b*root) % (prime*prime)
            if step % prime or not step:
                raise ValueError("expected distinct split prime norms")
            yield prime, root, step

    def residues(self, alpha: Eis):
        """Endomorphism coefficients modulo q^2 and p^2, including nonunits."""
        return tuple((alpha.a+alpha.b*r) % (m*m) for m, r, _ in self._sides())

    def split(self, alpha: Eis):
        actions, steps = [], []
        for m, r, step in self._sides():
            x = (alpha.a+alpha.b*r) % (m*m)
            if not x % m:
                raise ValueError("a nonunit has no multiplicative displacement")
            actions.append(x % m)
            principal = pow(x, 1-m, m*m)
            steps.append((principal-1)//m * pow(step//m, -1, m) % m)
        return tuple(actions), tuple(steps)

    def rotation(self, alpha: Eis):
        """One rational representative agreeing with alpha to depth two."""
        actions, steps = self.split(alpha)
        q, p = self.curve.order, self.curve.p
        parts = [j*(s//m)*pow((1+2*r)*(p*q//m), -1, m) % m
                 for j, (m, r, s) in zip(steps, self._sides())]
        x, y = parts
        layer = y+p*((x-y)*pow(p, -1, q) % q)
        return Rotation.lift(self.curve, *actions).with_layer(self.curve, layer)
