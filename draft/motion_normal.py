"""Normal forms under fixed, invertible affine recalibration. See note 176."""
from dataclasses import dataclass
from math import gcd

from .eisenstein import Eis, ZERO
from .frobenius_phase import FrobeniusPhase


@dataclass(frozen=True)
class NormalForm:
    """The canonical update and the frame y = scale*x + shift taking us to it.

    For a walk (start supplied), the canonical update need only agree
    along the transformed walk. Compare keys, not the witnessing frames.
    """
    modulus: int
    linear: int
    offset: int
    scale: int
    shift: int
    walk: bool

    @property
    def key(self):
        return self.modulus, self.walk, self.linear, self.offset

    def apply(self, x):
        return (self.scale*x+self.shift) % self.modulus

    def undo(self, y):
        return (y-self.shift)*pow(self.scale, -1, self.modulus) % self.modulus

    def frame_to(self, other):
        """Return (u,c) mapping this input problem to the other one."""
        if self.key != other.key:
            raise ValueError("inequivalent normal forms")
        n = self.modulus
        inv = pow(other.scale, -1, n)
        return self.scale*inv % n, (self.shift-other.shift)*inv % n


def local_normal(m, level, linear, offset, *, start=None):
    """For prime m, classify the entire map, or one walk with its time zero."""
    if level < 1:
        raise ValueError("positive level required")
    n = m**level
    a, b = linear % n, offset % n
    if start is not None:
        v = ((a-1)*start+b) % n
        d = gcd(v, n)
        u = pow(v//d, -1, n) if v else 1
        return NormalForm(n, a % (n//d), d % n, u, -u*start % n, True)

    g = gcd(a-1, n)
    if b % g == 0:
        # Solve (a-1)c=b so the transformed offset vanishes.
        c = (b//g)*pow((a-1)//g, -1, n//g) % (n//g) if g < n else 0
        return NormalForm(n, a, 0, 1, c, False)
    t = gcd(b, g)
    return NormalForm(n, a, t, pow(b//t, -1, n), 0, False)


def motion_normal(cover, linear: Eis, offset: Eis = ZERO, *, level=1, start=None):
    """Outer and inner normal forms of supplied exact common commands."""
    if level < 1:
        raise ValueError("positive level required")
    if level == 1:
        labels = cover.labels
    else:
        sides = FrobeniusPhase.paired(cover.pair.curve, level)

        def labels(z):
            return tuple(side.evaluate(z) for side in sides)
    primes = cover.pair.curve.order, cover.pair.curve.p
    initial = (None, None) if start is None else labels(start)
    return tuple(local_normal(m, level, a, b, start=x)
                 for m,a,b,x in zip(primes, labels(linear), labels(offset), initial))


def walk_separation(cover, first, second):
    """First inequivalent levels for two exact (linear, offset, start) triples.

    Equivalence allows a fixed invertible affine recalibration on each side.
    Infinity denotes agreement up to such calibration at every depth.
    """
    from math import inf
    from .jet_differences import _valuation

    a, b, x = first
    c, d, y = second
    v, w = (a-1)*x+b, (c-1)*y+d

    def level(prime):
        s, t = _valuation(v, prime), _valuation(w, prime)
        if s != t:
            return min(s,t)+1
        if s == inf:
            return inf
        return 1+s+_valuation(a-c, prime)

    return level(cover.rho), level(cover.pi)
