"""Principal-unit exponent in actual Frobenius units, note 163."""
from dataclasses import dataclass

from .eisenstein import Eis


@dataclass(frozen=True)
class FrobeniusPhase:
    prime: int
    depth: int
    root: int
    frobenius: int

    @classmethod
    def paired(cls, curve, depth=3):
        """Return both sides in the common orientation of CMLift."""
        if depth < 2:
            raise ValueError("need depth at least two")
        sides = []
        for m, w, pi in ((curve.order, curve.glv_lambda(), curve.pi),
                         (curve.p, curve.beta, 1-curve.pi)):
            n = m**depth
            w = pow(w, n//m, n)
            f = (pi.a+pi.b*w) % n
            if (w*w+w+1) % n or f % m != 1 or f % (m*m) == 1:
                raise ValueError("expected a split prime with primitive Frobenius step")
            sides.append(cls(m, depth, w, f))
        return tuple(sides)

    @property
    def modulus(self):
        return self.prime**self.depth

    def evaluate(self, alpha: Eis):
        return (alpha.a+alpha.b*self.root) % self.modulus

    def teich(self, a):
        return pow(a, self.modulus//self.prime, self.modulus)

    def phase(self, x):
        """Return j with x=T(x)*Fr**j, modulo prime**(depth-1)."""
        m, n = self.prime, self.modulus
        if x % m == 0:
            raise ValueError("phase requires a unit")
        rest = x*pow(self.teich(x), -1, n) % n
        result, place, step = 0, 1, self.frobenius
        for _ in range(self.depth-1):
            scale = m*place
            digit = (rest-1)//scale * pow((step-1)//scale, -1, m) % m
            result += place*digit
            place *= m
            rest = rest*pow(step, -digit, n) % n
            step = pow(step, m, n)
        return result

    def triangle(self, r):
        """Exponent of (1+T(r))/T(1+r). Undefined for r=-1 mod m."""
        return self.phase(1+self.teich(r))

    def triple(self, r):
        """Ordered phases at r, w*r, w^2*r. None marks an opposite edge."""
        m = self.prime
        ratios = (r*self.root**i % m for i in range(3))
        return tuple(None if t == m-1 else self.triangle(t) for t in ratios)

    def modes(self, r):
        """Unnormalized three-point Fourier transform in the exponent ring."""
        values = self.triple(r)
        if None in values:
            raise ValueError("opposite edge has no multiplicative phase")
        order = self.modulus//self.prime
        return tuple(sum(x*pow(self.root, (-i*k) % 3, order)
                         for i, x in enumerate(values)) % order for k in range(3))
