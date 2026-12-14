"""A square-zero extension on paired jets, see notes 169–170."""
from .eisenstein import Eis
from .frobenius_phase import FrobeniusPhase
from .jet_cover import JetCover
from .witt_carry import WittCarry


class JetAlgebra:
    """Use the cover marks as the point part of one, or zero for unmarked.

    The scalar components are the opposite tangent digits. The residual
    components are points, never discrete logarithms of those points.
    """
    def __init__(self, jets: JetCover, *, marked=True):
        self.jets = jets
        self.pair = jets.cover.pair
        self.orders = (jets.inner.kernel_order, jets.outer.kernel_order)
        self.origin = jets.cover.marks if marked else (None, None)

    def _scale(self, labels, points):
        k, a = labels
        P, R = points
        q, p = self.pair.curve.order, self.pair.curve.p
        return self.pair.curve.mul(k % q, P), self.pair.companion.mul(a % p, R)

    def join(self, labels, residual=(None, None)):
        """Put scalar pair and point residual into the two lifted charts."""
        k, a = labels
        P, R = self.pair.add(self._scale(labels, self.origin), residual)
        return self.jets.outer.join(P, a), self.jets.inner.join(R, k)

    def split(self, X):
        """Return ((outer scalar, inner scalar), (outer error, inner error))."""
        P, a = self.jets.outer.split(X[0])
        R, k = self.jets.inner.split(X[1])
        return (k, a), self.pair.add((P, R), self._scale((-k, -a), self.origin))

    @property
    def one(self):
        return self.join((1, 1))

    def product(self, X, Y):
        """Multiply two arbitrary paired jets, including nonunits."""
        x, U = self.split(X)
        y, V = self.split(Y)
        labels = tuple(a*b % m for a,b,m in zip(x,y,self.orders))
        return self.join(labels, self.pair.add(self._scale(x, V), self._scale(y, U)))

    def power(self, X, n):
        """Closed power law. Negative powers require both scalar digits nonzero."""
        if n == 0:
            return self.one
        x, U = self.split(X)
        labels = tuple(pow(a, n, m) for a,m in zip(x,self.orders))
        derivative = tuple(n*pow(a, n-1, m) for a,m in zip(x,self.orders))
        return self.join(labels, self._scale(derivative, U))

    def log_residual(self, X):
        """Normalized residual in the additive point pair, defined on units."""
        x, U = self.split(X)
        return self._scale(tuple(pow(a, -1, m) for a,m in zip(x,self.orders)), U)

    def lift_action(self, alpha: Eis):
        """Teichmüller lift of a base action, forgetting any principal part.

        Preserves composition, including singular actions. For a unit this
        selects the unique descending multiplier of the same order.
        """
        labels = self.jets.cover.labels(alpha)
        primes = self.pair.curve.order, self.pair.curve.p
        return self.join(tuple(pow(x, n//m, n)
                               for x,m,n in zip(labels, primes, self.orders)))

    def descends(self, X):
        """Whether multiplication by X induces an action on lowered pairs."""
        return self.split(X)[1] == (None, None)

    def act_on_points(self, X, points):
        """Apply a descending multiplier to an affine pair without lifting it."""
        labels, residual = self.split(X)
        if residual != (None, None):
            raise ValueError("product depends on the input lift")
        return self._scale(labels, points)

    def witt_add(self, X, Y):
        """Optional depth-two command addition. Changes ordinary jet addition."""
        if self.jets.level != 1:
            raise ValueError("Witt addition is a separate first-jet convention")
        x, _ = self.split(X)
        y, _ = self.split(Y)
        sides = FrobeniusPhase.paired(self.pair.curve, 2)
        carry = tuple(WittCarry(A).coefficient(a, b) for A,a,b in zip(sides, x, y))
        correction = self.jets.lift(self._scale(carry, self.jets.cover.marks))
        return self.jets.add(self.jets.add(X, Y), correction)

    def from_command(self, alpha: Eis):
        """Encode a paired CM command through depth two, including nonunits.

        Preserves products and witt_add, not ordinary jet addition. Uses
        the cover marks to encode the two Frobenius defects as points.
        """
        if self.jets.level != 1:
            raise ValueError("use JetCover.from_address on second jets")
        labels = self.jets.cover.labels(alpha)
        sides = FrobeniusPhase.paired(self.pair.curve, 2)
        weights = []
        for A in sides:
            m = A.prime
            x = A.evaluate(alpha)
            u = (A.frobenius-1)//m
            weights.append((x-A.teich(x))//m * pow(u, -1, m) % m)
        return self.join(labels, self._scale(weights, self.jets.cover.marks))
