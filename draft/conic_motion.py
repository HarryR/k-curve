"""Projective motion for the marked conic chart of note 188. See note 189."""
from dataclasses import dataclass

from .conic_frame import ConicFrame
from .motion import _point


@dataclass(frozen=True)
class ConicMotion:
    """A fixed translation anchor and trusted states (R,K,Z) for (r,k)=(R/Z,K/Z).

    Use None for infinity. The marked point of the frame is the translation
    anchor. Coordinates of a state itself are independent of the mark.
    """
    frame: ConicFrame

    def start(self, point):
        P = _point(self.frame.curve,point)
        if P is None:
            return None
        x,y = P
        if not x or not y:
            raise ValueError("nonzero affine coordinates required")
        p = self.frame.curve.p
        return y*y%p, x*y%p, pow(x,3,p)

    def unpack(self, value):
        """Read an existing valid marked code without an affine round trip."""
        readings = self.frame.unpack_readings(value)
        return None if readings is None else (*readings,1)

    def readings(self, state):
        if state is None:
            return None
        R,K,Z = state
        p = self.frame.curve.p
        inv = pow(Z,-1,p)
        return R*inv%p, K*inv%p

    def pack(self, state):
        if state is None:
            return 0
        return self.frame.pack_readings(*self.readings(state))

    def point(self, state):
        if state is None:
            return None
        R,K,Z = state
        p = self.frame.curve.p
        inv = pow(K,-1,p)
        ratio = R*inv%p
        x = ratio*Z%p*inv%p
        return x, ratio*x%p

    def rotate(self, state, turns=1, negate=False):
        if state is None:
            return None
        R,K,Z = state
        E = self.frame.curve
        unit = pow(E.beta,turns%3,E.p)
        return R, (-K if negate else K)*unit%E.p, Z

    def double(self, state):
        if state is None:
            return None
        R,K,Z = state
        p = self.frame.curve.p
        H = (9*Z-8*R)%p
        F = (36*R*Z-27*Z*Z-8*R*R)%p
        return F*F%p, 2*K*F%p*H%p, Z*H%p*(H*H%p)%p

    def tau(self, state):
        """The norm-three command 1-omega."""
        if state is None:
            return None
        R,K,Z = state
        E = self.frame.curve
        p = E.p
        H,D = (9*Z-8*R)%p, (4*R-3*Z)%p
        return R*(H*H%p)%p, (1-E.beta)*K%p*H%p*D%p, D*(D*D%p)%p

    def translate(self, state):
        """Add the fixed mark through a mixed Jacobian chord, without inversion."""
        x,y = self.frame.mark
        if state is None:
            return self.start((x,y))
        R,K,Z = state
        p = self.frame.curve.p
        # Jacobian (X,Y,K) represents (X/K²,Y/K³).
        X = R*Z%p
        Y = R*X%p
        k2 = K*K%p
        h = (x*k2-X)%p
        v = (y*k2%p*K-Y)%p
        if h == 0:
            return self.double(state) if v == 0 else None
        h2 = h*h%p
        h3 = h*h2%p
        w = X*h2%p
        A = (v*v-h3-2*w)%p
        B = (v*(w-A)-Y*h3)%p
        return B*B%p, A*B%p*(K*h%p)%p, A*A%p*A%p
