"""Six translated abscissas in a marked j=0 frame. See note 138."""
from __future__ import annotations

from .base import Point
from .curve import Curve
from .motion import Endpoint, _point

Samples = tuple[int | None, ...]


class TranslationSpectrum:
    """Translate by the six images of a fixed mark under g = -phi."""

    def __init__(self, curve: Curve, mark: Endpoint):
        G = _point(curve, mark)
        if G is None or not all(G):
            raise ValueError("expected a mark with six distinct orientations")
        self.curve, self.mark = curve, G
        p = curve.p
        X, Y = G
        self.steps = tuple((X*pow(curve.beta, i, p) % p, (-1)**i*Y % p)
                           for i in range(6))

    def samples(self, point: Endpoint) -> Samples:
        """Read x(P + g^i G). None denotes the identity."""
        E = self.curve
        P = _point(E, point)
        return tuple(None if (Q := E.add(P, step)) is None else Q[0]
                     for step in self.steps)

    def _finite(self, samples: Samples) -> tuple[int, ...]:
        if len(samples) != 6 or any(x is None for x in samples):
            raise ValueError("expected six finite abscissas")
        return tuple(int(x) % self.curve.p for x in samples)

    def orientation(self, samples: Samples) -> int:
        """Mode 5 of the ordered six samples, with root -beta."""
        p, root = self.curve.p, -self.curve.beta
        z = self._finite(samples)
        return sum(pow(root, i, p)*x for i, x in enumerate(z))*pow(6, -1, p) % p

    def modes(self, samples: Samples) -> tuple[int, ...]:
        """All six Fourier coefficients F_j, with F_5 equal to orientation()."""
        p, root = self.curve.p, -self.curve.beta
        z = self._finite(samples)
        powers = [pow(root, i, p) for i in range(6)]
        scale = pow(6, -1, p)
        return tuple(sum(powers[-i*j % 6]*x for i, x in enumerate(z))*scale % p
                     for j in range(6))

    def ratios(self, samples: Samples) -> tuple[int, int]:
        """The two linear readings in X^3 from note 139, off the mark orbit."""
        p = self.curve.p
        X, Y = self.mark
        _, f1, f2, _, _, f5 = self.modes(samples)
        if not f5:
            raise ValueError("ratios require a nonzero orientation mode")
        inv = pow(f5, -1, p)
        return 3*X*f1*inv % p, -2*Y*f2*inv % p

    def recover_pair(self, samples: Samples, other: TranslationSpectrum,
                     second: Samples) -> Point:
        """Interpolate the two mark readings and check both rings of abscissas."""
        E, p = self.curve, self.curve.p
        if (other.curve.p, other.curve.b) != (p, E.b):
            raise ValueError("expected marks on the same curve")
        s, t = pow(self.mark[0], 3, p), pow(other.mark[0], 3, p)
        if s == t:
            raise ValueError("marks must have distinct sixfold orbits")
        if None in samples or samples == tuple(step[0] for step in self.steps):
            P = self.recover(samples)
        elif None in second:
            P = other.recover(second)
        else:
            u, v = self.ratios(samples)
            w, z = other.ratios(second)
            if v == z:
                raise ValueError("inconsistent mark readings")
            x = (s*w-t*u)*pow(2*(s-t), -1, p) % p
            y = (s-t)*pow(v-z, -1, p) % p
            P = x, y
        if not E.on_curve(P) or self.samples(P) != samples or other.samples(P) != second:
            raise ValueError("inconsistent pair of translated rings")
        return P

    def moments(self, samples: Samples) -> tuple[int, int, int]:
        """Cubic transform of scaled reciprocal differences of opposite samples."""
        p, beta = self.curve.p, self.curve.beta
        z = self._finite(samples)
        if any(z[i] == z[i+3] for i in range(3)):
            raise ValueError("opposite samples coincide")
        d = [-4*self.steps[i][1]*pow(z[i]-z[i+3], -1, p) % p for i in range(3)]
        return tuple(sum(pow(beta, -i*j, p)*d[i] for i in range(3))*pow(3, -1, p) % p
                     for j in range(3))

    def recover(self, samples: Samples) -> Point:
        """Recover the signed affine point and verify all six original readings."""
        if len(samples) != 6:
            raise ValueError("expected six abscissas")
        E, (X, _) = self.curve, self.mark
        p = E.p
        if None in samples:
            # Exactly one step takes the point to the identity.
            P = self.steps[(samples.index(None)+3) % 6]
        elif samples == tuple(step[0] for step in self.steps):
            P = None
        else:
            a, b, c = self.moments(samples)
            if not c or (b*b-4*a*c) % p:
                raise ValueError("inconsistent reciprocal differences")
            P = (-X*b*pow(2*c, -1, p) % p, X*X*pow(c, -1, p) % p)
        if not E.on_curve(P) or self.samples(P) != samples:
            raise ValueError("inconsistent translated abscissas")
        return P
