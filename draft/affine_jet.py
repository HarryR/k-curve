"""First and second arithmetic jets on a fixed j=0 model, with distinct prime p and q."""
from dataclasses import dataclass

from .curve import Curve
from .eisenstein import Eis
from .motion import _point


@dataclass(frozen=True)
class FormalJet:
    """Nonzero jet over infinity with parameter -X/Y = p*t mod p^(level+1)."""
    t: int


@dataclass(frozen=True)
class AffineJet:
    """The coefficient B = T(b)+p*offset selects the lifted model."""
    curve: Curve
    offset: int = 0
    level: int = 1

    @property
    def kernel_order(self):
        return self.curve.p**self.level

    @property
    def modulus(self):
        return self.curve.p*self.kernel_order

    def __post_init__(self):
        if self.level not in (1, 2):
            raise ValueError("supported jet levels are 1 and 2")
        if self.curve.order % self.curve.p == 0:
            raise ValueError("torsion section requires order prime to the field characteristic")

    def teich(self, a):
        return pow(a, self.kernel_order, self.modulus)

    def delta(self, a):
        p = self.curve.p
        return (a-self.teich(a))//p % p

    @property
    def coefficient(self):
        p = self.curve.p
        return (self.teich(self.curve.b)+p*self.offset) % self.modulus

    def normal(self, P):
        """Forced value of 2y delta(Y) - 3x² delta(X)."""
        x, y = P
        return self.delta(self.teich(x)**3+self.coefficient)

    def lift(self, P, dx=0):
        """Prescribe X=T(x)+p*dx. Infinity uses the identity section."""
        if P is None:
            return None
        p = self.curve.p
        x, y = P
        if not self.curve.on_curve(P) or not y % p:
            raise ValueError("expected a curve point in the y != 0 chart")
        dy = (self.normal(P)+3*x*x*dx)*pow(2*y, -1, p) % p
        X, Y = (self.teich(x)+p*dx) % self.modulus, (self.teich(y)+p*dy) % (p*p)
        if self.level == 2:
            Y = (Y-(Y*Y-X**3-self.coefficient)*pow(2*Y, -1, self.modulus)) % self.modulus
        return X, Y

    def truncate(self, Q):
        """Reduce one level, including points over infinity."""
        P = self.lower(Q)
        if self.level == 1:
            return P
        p = self.curve.p
        if isinstance(Q, FormalJet):
            return FormalJet(Q.t % p) if Q.t % p else None
        if Q is not None:
            return Q[0] % (p*p), Q[1] % (p*p)
        return None

    def lower(self, Q):
        """Canonical reduction to the base curve, forgetting the tangent."""
        if Q is None:
            return None
        p = self.curve.p
        if isinstance(Q, FormalJet):
            if not 0 < Q.t < self.kernel_order:
                raise ValueError("use None for zero and a reduced nonzero formal digit")
            return None
        X, Y = Q
        if (Y*Y-X**3-self.coefficient) % self.modulus:
            raise ValueError("point is off the lifted model")
        return X % p, Y % p

    def split(self, Q):
        """Return (base point, kernel digit relative to the torsion lift)."""
        P = self.lower(Q)
        if P is None:
            return None, 0 if Q is None else Q.t
        return P, self._difference(Q, self.project(Q))

    def _difference(self, P, Q):
        """Parameter of P-Q for equal finite reductions, using Q as origin."""
        p = self.curve.p
        x,y = Q
        inv = pow(2*y, -1, self.kernel_order)
        t = (P[0]-x)//p * inv % self.kernel_order
        return (t-3*x*x*p*t*t*inv) % self.kernel_order

    def join(self, P, t=0):
        """Inverse of split, using the invariant differential dx/(2y)."""
        return self.shift(self.torsion(_point(self.curve, P)), t)

    def shift(self, Q, t):
        """Add a kernel element directly, including over infinity."""
        p = self.curve.p
        if Q is None or isinstance(Q, FormalJet):
            t = (t+(0 if Q is None else Q.t)) % self.kernel_order
            return FormalJet(t) if t else None
        x,y = Q
        # Flow of (2y, 3x²) through quadratic order in the formal parameter.
        z = p*(t % self.kernel_order)
        return ((x+2*y*z+3*x*x*z*z) % self.modulus,
                (y+3*x*x*z+6*x*y*z*z) % self.modulus)

    def add(self, P, Q):
        """Group law in the affine and formal charts."""
        if P is None or Q is None:
            return Q if P is None else P
        if isinstance(P, FormalJet):
            return self.shift(Q, P.t)
        if isinstance(Q, FormalJet):
            return self.shift(P, Q.t)
        p = self.curve.p
        n = self.modulus
        x,y = P
        u,v = Q
        if (u-x) % p:
            slope = (v-y)*pow(u-x, -1, n) % n
        elif (v+y) % p:
            slope = (u*u+u*x+x*x)*pow(v+y, -1, n) % n
        else:
            # P and -Q have the same reduction. Compare invariant tangents.
            return self.shift(None, self._difference(P, (u, -v)))
        z = (slope*slope-x-u) % n
        return z, (slope*(x-z)-y) % n

    def multiple(self, k, P):
        """Signed multiples on the entire lifted group."""
        if isinstance(P, FormalJet):
            return self.shift(None, k*P.t)
        if k < 0 and P is not None:
            P = P[0], -P[1] % self.modulus
        R = None
        for bit in bin(abs(k))[2:]:
            R = self.add(R, R)
            if bit == '1':
                R = self.add(R, P)
        return R

    def act(self, alpha: Eis, Q):
        """Local CM action on either chart, with no scalar labels required."""
        if Q is None:
            return None
        E = self.curve
        if isinstance(Q, FormalJet):
            return self.shift(None, (alpha.a+alpha.b*self.teich(E.beta))*Q.t)
        phi = self.teich(E.beta)*Q[0] % self.modulus, Q[1]
        return self.add(self.multiple(alpha.a, Q), self.multiple(alpha.b, phi))

    def project(self, Q):
        """Apply pi^level, keeping the torsion section and removing the kernel."""
        return self.act(self.curve.pi**self.level, Q)

    def torsion(self, P):
        """Unique lift of the same prime-to-p order on this model."""
        return self.project(self.lift(P))

    def tangent(self, P):
        """Torsion lift minus dx=0 lift in the invariant differential dx/(2y)."""
        if P is None:
            return 0
        return self.delta(self.torsion(P)[0])*pow(2*P[1], -1, self.curve.p) % self.curve.p

    def invariant(self, P):
        """Relative first digit of X³/B on the torsion section (nonzero x)."""
        p = self.curve.p
        dx = self.delta(self.torsion(P)[0])
        return (3*dx*pow(P[0], -1, p)-self.offset*pow(self.curve.b, -1, p)) % p
