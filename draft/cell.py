"""Integral actions on the Hurwitz lattice, including words mixing the 24-cell
and Frame's D6 star. Columns use the Z12 power basis so equality tests the
whole map, even for a starting vector with a nontrivial stabilizer.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import cache
from itertools import combinations
from typing import Callable, NamedTuple

from .base import Point
from .curve import Curve
from .eisenstein import ONE, ZERO, Eis
from .extension import ExtensionCurve
from .frame import Frame
from .gauss import GaussFrame
from .hurwitz import HI, HW, HURWITZ_UNITS, Hurwitz, OrientedMetrics
from .navigation import Move, Navigator
from .torus import Z12, ZETA12

_BASIS = tuple(Hurwitz.from_z12(ZETA12**n) for n in range(4))
_PROBES = _BASIS + tuple(a+b for a, b in combinations(_BASIS, 2))
_FORMS = tuple(zip(*(q.metrics() for q in _PROBES)))


@dataclass(frozen=True, slots=True)
class LatticeAction:
    """A Z-linear operator. A * B applies B first, like Move."""

    columns: tuple[tuple[int, int, int, int], ...]

    @classmethod
    def _images(cls, f: Callable[[Hurwitz], Hurwitz]) -> LatticeAction:
        return cls(tuple(f(q).to_z12().c for q in _BASIS))

    @classmethod
    def left(cls, unit: Hurwitz) -> LatticeAction:
        if unit.norm() != 1:
            raise ValueError("expected a Hurwitz unit")
        return cls._images(lambda q: unit * q)

    @classmethod
    def right(cls, unit: Hurwitz) -> LatticeAction:
        if unit.norm() != 1:
            raise ValueError("expected a Hurwitz unit")
        return cls._images(lambda q: q * unit)

    @classmethod
    def from_move(cls, m: Move) -> LatticeAction:
        """Act on the vector itself, independent of the navigator's fold."""
        if m.det().norm() != 1:
            raise ValueError("expected a unimodular move")

        def transform(q):
            u, v = q.eis_coords()
            return Hurwitz.from_eis_coords(m.a*u + m.b*v, m.c*u + m.d*v)
        return cls._images(transform)

    def _apply(self, coords):
        a, b, c, d = coords
        return tuple(a*x + b*y + c*z + d*t for x, y, z, t in zip(*self.columns))

    def __mul__(self, other: LatticeAction) -> LatticeAction:
        return LatticeAction(tuple(self._apply(c) for c in other.columns))

    @staticmethod
    def word(*steps: LatticeAction) -> LatticeAction:
        """Compose in chronological order, so word(A, B) acts as B * A."""
        result = IDENTITY
        for step in steps:
            result = step * result
        return result

    def inverse(self) -> LatticeAction:
        from sympy import Matrix
        # The stored tuples are rows of the transpose, so invert that directly.
        inverse = Matrix(self.columns).inv()
        if not all(x.is_Integer for x in inverse):
            raise ValueError("inverse does not preserve the lattice")
        return LatticeAction(tuple(tuple(map(int, row)) for row in inverse.tolist()))

    def z12(self, z: Z12) -> Z12:
        return Z12(*self._apply(z.c))

    def __call__(self, q: Hurwitz) -> Hurwitz:
        return Hurwitz.from_z12(self.z12(q.to_z12()))

    def frame(self, f: Frame) -> Frame:
        if f.word is None:
            raise ValueError("the identity has no lattice vector")
        q = self(Hurwitz.from_eis_coords(*f.vector))
        return Frame.from_vector(f.curve, *q.eis_coords())

    def gaussian(self, f: GaussFrame) -> GaussFrame:
        return self.z12(Z12.from_gauss_frame(f)).gauss_frame()

    def as_move(self) -> Move | None:
        """An Eisenstein matrix exists exactly when the action commutes with L_w."""
        if self * LEFT_W != LEFT_W * self:
            return None
        a, c = self(_BASIS[0]).eis_coords()
        b, d = self(HI).eis_coords()
        return Move(a, b, c, d)

    def navigator(self, nav: Navigator) -> Navigator:
        """Left-act on both columns of the carried basis without refolding."""
        m = self.as_move()
        if m is None:
            raise ValueError("basis transport requires Eisenstein linearity")
        return Navigator(nav.curve, (m * Move.from_matrix(nav.F)).matrix(), nav.scale)

    def point_pair(self, curve: Curve | ExtensionCurve, P, Q):
        """Apply a CM matrix to two group elements, using the curve group law."""
        m = self.as_move()
        if m is None:
            raise ValueError("point-pair action requires Eisenstein linearity")

        def cm(z, point):
            if point is None:
                return None
            if isinstance(curve, ExtensionCurve):
                phi = (curve.F.embed(curve.base.beta) * point[0], point[1])
            else:
                phi = curve.phi(point)
            return curve.add(curve.mul(z.a, point), curve.mul(z.b, phi))

        return (curve.add(cm(m.a, P), cm(m.b, Q)),
                curve.add(cm(m.c, P), cm(m.d, Q)))

    def gaussian_linear(self) -> bool:
        return self * J == J * self

    def multiplier(self) -> Z12 | None:
        """If linear over both subrings, multiplication by the image of 1."""
        if self.gaussian_linear() and self * LEFT_W == LEFT_W * self:
            return Z12(*self.columns[0])
        return None

    def metric_action(self) -> tuple[str | None, str | None]:
        """Which input form equals each output form globally? None means neither.

        Values on the basis and six pair sums determine a quadratic form.
        """
        minus, plus = zip(*(self(q).metrics() for q in _PROBES))

        def identify(form):
            if form == _FORMS[0]:
                return "minus"
            if form == _FORMS[1]:
                return "plus"
            return None
        return identify(minus), identify(plus)


IDENTITY = LatticeAction._images(lambda q: q)
LEFT_W = LatticeAction.left(HW)
J = LatticeAction.right(HI)
TAU = LatticeAction.from_move(Move(ZERO, ONE, -ONE, ONE))
SIGMA = LatticeAction.from_move(Move(ZERO, ONE, ONE, ZERO))


class StarProfile(NamedTuple):
    """Four shell readings on q, tau(q) and tau^2(q)."""

    initial: OrientedMetrics
    tau_minus: int
    tau2_minus: int

    @classmethod
    def measure(cls, q: Hurwitz) -> StarProfile:
        t = TAU(q)
        return cls(q.metrics(), t.norm(), TAU(t).norm())

    @classmethod
    def point(cls, curve: Curve, P: Point) -> StarProfile:
        """Measure the canonical affine lift, with no choice of common phase."""
        if P is None or not curve.on_curve(P):
            raise ValueError("a point profile requires an affine curve point")
        x, y = P
        return cls.measure(Hurwitz.from_eis_coords(curve.lift(x), curve.lift(y)))

    def points(self, curve: Curve) -> tuple[tuple[int, int], ...]:
        """All affine points with this profile, by intersecting its ray with E."""
        from sympy.polys.domains import ZZ
        from sympy.polys.galoistools import gf_factor

        p = curve.p
        a, b, _ = self.gram()
        if not (0 <= 3*a <= p and 0 <= 3*b <= p):
            return ()
        if a == 0:
            coeffs = [1, 0, -curve.b]  # x=0, solve for y
        else:
            t = self.slope(curve)
            coeffs = [1, -t*t, 0, curve.b]  # y=t*x
        _, factors = gf_factor([c % p for c in coeffs], p, ZZ)
        result = []
        for factor, _ in factors:
            if len(factor) == 2:
                root = int(-factor[1] % p)
                P = (0, root) if a == 0 else (root, t*root % p)
                if self.point(curve, P) == self:
                    result.append(P)
        return tuple(sorted(result))

    @classmethod
    def chord(cls, curve: Curve, P: Point, Q: Point) -> StarProfile:
        """Lift a secant or tangent direction. Vertical lines have N(u)=0."""
        return cls.measure(cls.chord_vector(curve, P, Q))

    @staticmethod
    def chord_vector(curve: Curve, P: Point, Q: Point) -> Hurwitz:
        if P is None or Q is None:
            raise ValueError("a chord profile requires two affine points")
        if not curve.on_curve(P) or not curve.on_curve(Q):
            raise ValueError("both points must lie on the curve")
        x, y = P
        if P == Q:
            dx, dy = 2*y, 3*x*x
        else:
            dx, dy = Q[0]-x, Q[1]-y
        return Hurwitz.from_eis_coords(curve.lift(dx), curve.lift(dy))

    def gram(self) -> tuple[int, int, Eis]:
        """Recover N(u), N(v), conj(u)*v from the three rotated energies and D."""
        x, d = self.initial.energy, self.initial.area
        y, z = self.tau_minus + d, self.tau2_minus + d
        a = (x + z - y) // 2
        b = x - a
        trace = x - (y - b)  # N(u)+N(v)-N(v-u)
        return a, b, Eis((trace + d) // 2, d)

    def slope(self, curve: Curve) -> int:
        """Evaluate v/u mod pi when N(u) is invertible. Use curve.lift for u."""
        a, _, cross = self.gram()
        if a % curve.p == 0:
            raise ValueError("slope requires N(u) invertible modulo p")
        return curve.ev(cross) * pow(a, -1, curve.p) % curve.p

    def transport(self, action: LatticeAction) -> StarProfile:
        """Update the four readings without the original lift via conjugate(M) G M^t."""
        m = action.as_move()
        if m is None:
            raise ValueError("Gram transport requires Eisenstein linearity")
        a, b, cross = self.gram()

        def inner(x, y, z, t):
            return (x.conj() * (a*z + cross*t)
                    + y.conj() * (cross.conj()*z + b*t))

        u2 = inner(m.a, m.b, m.a, m.b).a
        v2 = inner(m.c, m.d, m.c, m.d).a
        uv = inner(m.a, m.b, m.c, m.d)
        x, d = u2 + v2, uv.b
        diff = x - uv.trace()
        return StarProfile(OrientedMetrics(x-d, x+d), v2+diff-d, u2+diff-d)


@cache
def cell_symmetries() -> frozenset[LatticeAction]:
    """All 1152 symmetries, including orientation reversals."""
    # Left/right products have kernel (+1,+1),(-1,-1). Conjugation and
    # swapping two imaginary axes give four cosets of this subgroup.
    swap = LatticeAction._images(lambda q: Hurwitz(q.r2, q.j2, q.i2, q.k2))
    conj = LatticeAction._images(Hurwitz.conj)
    left = [LatticeAction.left(u) for u in HURWITZ_UNITS]
    right = [LatticeAction.right(u) for u in HURWITZ_UNITS]
    products = {a*b for a in left for b in right}
    return frozenset(g*p for g in (IDENTITY, swap, conj, swap*conj) for p in products)
