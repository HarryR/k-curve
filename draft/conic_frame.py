"""A line and a parabola give a marked coordinate in W_2(F_p), note 188."""
from dataclasses import dataclass

from .base import Point
from .curve import Curve
from .motion import _point


@dataclass(frozen=True)
class ConicFrame:
    """Encode a signed point in the coordinate prime, with the mark at 1."""
    curve: Curve
    mark: Point

    def __post_init__(self):
        mark = _point(self.curve,self.mark)
        if mark is None or not all(mark):
            raise ValueError("the mark must have nonzero x and y")
        object.__setattr__(self,"mark",mark)

    def readings(self, point):
        """Return the slope y/x and the parabola coefficient y/x²."""
        P = _point(self.curve,point)
        if P is None or not all(P):
            raise ValueError("this chart requires nonzero x and y")
        x,y = P
        p = self.curve.p
        inv = pow(x,-1,p)
        line = y*inv % p
        return line, line*inv % p

    def intersect(self, line, parabola):
        """The unique nonzero intersection, checked against the curve."""
        p = self.curve.p
        if not line % p or not parabola % p:
            raise ValueError("both readings must be units")
        x = line*pow(parabola,-1,p) % p
        return _point(self.curve,(x,line*x % p))

    def encode(self, point):
        """Return zero at infinity and a normalized unit modulo p² elsewhere."""
        P = _point(self.curve,point)
        if P is None:
            return 0
        l,k = self.readings(P)
        return self.pack_readings(l*k,k)

    def pack_readings(self, r, k):
        """Encode supplied invariant r and orientation k from a valid point."""
        p = self.curve.p
        a,b = self.readings(self.mark)
        unit = k*pow(b,-1,p) % p
        return pow(unit,p,p*p)*(1+p*((r-a*b)%p)) % (p*p)

    def decode(self, value):
        """Invert on the image, rejecting invalid residues."""
        readings = self.unpack_readings(value)
        if readings is None:
            return None
        r,k = readings
        return self.intersect(r*pow(k,-1,self.curve.p) % self.curve.p,k)

    def unpack_readings(self, value):
        """Split a code into (r,k). Use decode to check curve membership."""
        p = self.curve.p
        value %= p*p
        if not value:
            return None
        unit = value % p
        if not unit:
            raise ValueError("a nonzero placement must be a unit")
        a,b = self.readings(self.mark)
        k = unit*b % p
        relative = (value*pow(pow(unit,p,p*p),-1,p*p) % (p*p)-1)//p
        return (relative+a*b)%p,k
