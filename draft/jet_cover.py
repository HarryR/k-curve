"""Paired arithmetic extensions in a marked Eisenstein cover (note 168)."""
from .affine_jet import AffineJet
from .frobenius_phase import FrobeniusPhase
from .cover import EisensteinCover
from .eisenstein import Eis, ONE, ZERO


class JetCover:
    """Paired group operations, canonical reductions and marked encodings.

    lift(points) stores zero kernel digits. from_address(z) deliberately
    stores each supplied label in the opposite kernel as well.
    """

    def __init__(self, cover: EisensteinCover, offsets=(0, 0), *, level=1):
        self.cover = cover
        self.level = level
        self.outer = AffineJet(cover.pair.curve, offsets[0], level)
        self.inner = AffineJet(cover.pair.companion, offsets[1], level)

    def lift(self, points):
        """Canonical section, requiring only two points."""
        P, R = points
        return self.outer.join(P), self.inner.join(R)

    def lower(self, jets):
        X, Y = jets
        return self.outer.lower(X), self.inner.lower(Y)

    def add(self, left, right):
        return self.outer.add(left[0], right[0]), self.inner.add(left[1], right[1])

    def act(self, alpha: Eis, jets):
        """Eisenstein action in the cover orientation."""
        return self.outer.act(alpha, jets[0]), self.inner.act(alpha.conj(), jets[1])

    def move(self, jets, linear: Eis = ONE, offset: Eis = ZERO):
        """Lift cover.move, with a marked translation in both kernels."""
        return self.add(self.act(linear, jets), self.from_address(offset))

    def outer_points(self, X):
        """Outer reduction plus its kernel digit applied to the inner mark."""
        P, a = self.outer.split(X)
        return self.cover.pair.encode(P, a)

    def inner_points(self, Y):
        """Inner reduction plus its kernel digit applied to the outer mark."""
        R, k = self.inner.split(Y)
        return self.outer.curve.mul(k, self.cover.marks[0]), R

    def truncate(self, jets):
        return self.outer.truncate(jets[0]), self.inner.truncate(jets[1])

    @property
    def projector(self):
        """Common command keeping the entire outer-labelled factor."""
        pi = self.cover.pi
        return pi if self.level == 1 else pi**2*(3-2*pi)

    def labels(self, z: Eis):
        """Action on the two formal parameters in common orientation."""
        if self.level == 1:
            return self.cover.labels(z)
        return tuple(A.evaluate(z) for A in FrobeniusPhase.paired(self.outer.curve, self.level))

    def from_address(self, z: Eis):
        """Store the same marked pair in each extension using supplied labels."""
        k, a = self.labels(z)
        P, R = self.cover.points(z)
        return self.outer.join(P, a), self.inner.join(R, k)

    def address(self, jets):
        """Read explicitly retained labels, rejecting inconsistent pairs."""
        P, a = self.outer.split(jets[0])
        R, k = self.inner.split(jets[1])
        if self.level == 1:
            z = self.cover.join(k, a)
        else:
            p, q = self.outer.kernel_order, self.inner.kernel_order
            z = Eis(a+p*((k-a)*pow(p, -1, q) % q)) % (self.cover.period**self.level)
        if self.cover.points(z) != (P, R):
            raise ValueError("kernel digits do not encode the opposite marked points")
        return z
