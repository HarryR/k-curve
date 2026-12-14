"""Calibration and arithmetic progressions on paired jets (note 174)."""
from __future__ import annotations

from dataclasses import dataclass

from .companion import Pair
from .eisenstein import Eis
from .jet_cover import JetCover
from .motion import _point


def _parts(jets, state):
    P, a = jets.outer.split(state[0])
    R, k = jets.inner.split(state[1])
    return (k, a), (P, R)


def _subtract(E, P, Q):
    return E.add(P, E.mul(-1, Q))


@dataclass(frozen=True)
class JetLine:
    """Affine points = offset + crossed tangent digits times the two marks."""
    jets: JetCover
    marks: Pair
    offset: Pair = (None, None)

    @property
    def curves(self):
        return self.jets.outer.curve, self.jets.inner.curve

    def __post_init__(self):
        for name in ('marks', 'offset'):
            P, R = getattr(self, name)
            value = _point(self.curves[0], P), _point(self.curves[1], R)
            if name == 'marks' and None in value:
                raise ValueError("synchronization requires both marks nonzero")
            object.__setattr__(self, name, value)

    @classmethod
    def fit(cls, jets, states):
        """Fit from retained jets in one pass, allowing different witnesses per side."""
        it = iter(states)
        try:
            x0, P0 = _parts(jets, next(it))
        except StopIteration:
            raise ValueError("need lifted observations") from None
        curves = jets.outer.curve, jets.inner.curve
        marks = [None, None]
        for index, state in enumerate(it, 1):
            x, P = _parts(jets, state)
            for i, E in enumerate(curves):
                dx = (x[i]-x0[i]) % E.order
                dy = _subtract(E, P[i], P0[i])
                if dx and marks[i] is None and dy is not None:
                    marks[i] = E.mul(pow(dx, -1, E.order), dy)
                if (dx and marks[i] is None) or E.mul(dx, marks[i]) != dy:
                    raise ValueError(f"inconsistent observation {index} on component {i}")
        if None in marks:
            raise ValueError("underdetermined calibration: need distinct residues on both sides")
        offset = tuple(_subtract(E, P, E.mul(x % E.order, G))
                       for E,P,x,G in zip(curves, P0, x0, marks))
        return cls(jets, tuple(marks), offset)

    def points(self, labels):
        """Predicted affine pair for crossed kernel labels (k,a)."""
        k, a = labels
        return tuple(E.add(B, E.mul(x % E.order, G))
                     for E,B,x,G in zip(self.curves, self.offset, (k,a), self.marks))

    def at(self, labels):
        k, a = labels
        P, R = self.points((k,a))
        return self.jets.outer.join(P,a), self.jets.inner.join(R,k)

    def residual(self, state):
        x, P = _parts(self.jets, state)
        return tuple(_subtract(E,Y,Z) for E,Y,Z in zip(self.curves, P, self.points(x)))

    def step(self, states):
        """Verify equally spaced observations and return the oriented modular step."""
        previous = delta = None
        orders = self.jets.inner.kernel_order, self.jets.outer.kernel_order
        for index, state in enumerate(states):
            x, P = _parts(self.jets, state)
            if self.points(x) != P:
                raise ValueError(f"observation {index} is off the line")
            if previous is not None:
                diff = tuple((a-b) % m for a,b,m in zip(x,previous,orders))
                if delta is not None and diff != delta:
                    raise ValueError(f"spacing changes at observation {index}")
                delta = diff
            previous = x
        if delta is None:
            raise ValueError("need at least two observations for a step")
        return delta

    def closed_under_product(self, algebra):
        """Closure for the ordinary JetAlgebra product in the specified frame."""
        if algebra.jets is not self.jets:
            raise ValueError("use the same jet context")
        return self.offset == (None,None) and self.marks == algebra.origin


def affine_step(pair, points):
    """Check equal spacing of affine samples alone. No numerical labels needed."""
    previous = delta = None
    for index, (P,R) in enumerate(points):
        current = _point(pair.curve, P), _point(pair.companion, R)
        if previous is not None:
            diff = pair.add(current, pair.act(Eis(-1), previous))
            if delta is not None and diff != delta:
                raise ValueError(f"affine spacing changes at observation {index}")
            delta = diff
        previous = current
    if delta is None:
        raise ValueError("need at least two affine observations")
    return delta


def straight_starts(jets, linear, offset=Eis(0)):
    """All address starts for which repeated z -> linear*z+offset is equally spaced.

    Return ((r_q, d_q), (r_p, d_p)): each coordinate is r modulo d.
    None means no starts. The constraints concern the marked address line.
    """
    from math import gcd

    conditions = []
    orders = jets.inner.kernel_order, jets.outer.kernel_order
    for a, b, n in zip(jets.labels(linear), jets.labels(offset), orders):
        c, rhs = (a-1)**2, -(a-1)*b
        g = gcd(c,n)
        if rhs % g:
            return None
        d = n//g
        r = 0 if d == 1 else (rhs//g)*pow(c//g, -1, d) % d
        conditions.append((r,d))
    return tuple(conditions)
