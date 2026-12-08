"""Navigation as the GL_2(Z[omega]) Bianchi group acting on P^1(Z[omega]).

A `Move` is a 2x2 matrix over Z[omega] with unit determinant -- a step of the
field-side navigation group. `Navigator` carries the fold matrix and the
source lattice scale for repeated moves.

Frame.move_to(other) is the move between two directions, the D_6 star
on Frame are elliptic moves, and the torus unit U = 1 + zeta is a hyperbolic move.

Moves sort by the normalized trace  t_hat = tr^2 / det  (det a unit, so
t_hat = tr^2 * conj(det) in Z[omega]) into the three SL_2 regimes:

    elliptic    t_hat in {0,1,2,3}   finite order (the mu_6 / mu_4 cells, the star)
    parabolic   t_hat == 4           the CF digits L, R (shears)
    hyperbolic  otherwise            geodesics; fixed slopes are quadratic irrationals

The one law unifying them is Cayley-Hamilton,  M^2 = tr(M) M - det(M) I, so every
power is a two-term combination and `power(j)` is O(log j) -- the field-side
fast-forward (jump j steps along a repeated path, no scalar). See
notes/09_navigation-group.md.
"""
from __future__ import annotations

from typing import TYPE_CHECKING

from . import eis_canon
from .eisenstein import Eis, ZERO, ONE, UNITS

if TYPE_CHECKING:
    from .curve import Curve
    from .frame import Frame


class Move:
    """A GL_2(Z[omega]) move M = [[a, b], [c, d]] acting on slopes by the Mobius
    map z -> (a z + b)/(c z + d). Determinant is assumed to be a unit."""

    __slots__ = ("a", "b", "c", "d")

    def __init__(self, a: Eis, b: Eis, c: Eis, d: Eis):
        self.a, self.b, self.c, self.d = a, b, c, d

    @classmethod
    def identity(cls) -> "Move":
        return cls(ONE, ZERO, ZERO, ONE)

    @classmethod
    def from_matrix(cls, M) -> "Move":
        """From a 2x2 [[a, b], [c, d]] of Eis (e.g. Frame.relative_to)."""
        return cls(M[0][0], M[0][1], M[1][0], M[1][1])

    def matrix(self) -> list[list[Eis]]:
        return [[self.a, self.b], [self.c, self.d]]

    # --- group structure ----------------------------------------------------
    def trace(self) -> Eis:
        return self.a + self.d

    def det(self) -> Eis:
        return self.a * self.d - self.b * self.c

    def __mul__(self, o: "Move") -> "Move":
        """Compose (matrix product self . o)."""
        return Move(self.a * o.a + self.b * o.c, self.a * o.b + self.b * o.d,
                    self.c * o.a + self.d * o.c, self.c * o.b + self.d * o.d)

    def inverse(self) -> "Move":
        """Inverse (requires det a unit; 1/det = conj(det) since N(det)=1)."""
        u = self.det()
        if u not in UNITS:
            raise ValueError("inverse needs a unit determinant")
        ui = u.conj()
        return Move(ui * self.d, ui * (-self.b), ui * (-self.c), ui * self.a)

    def power(self, j: int) -> "Move":
        """M^j in O(log |j|) by repeated squaring (j < 0 inverts first). Every
        power is the Cayley-Hamilton combination F_j M - det F_{j-1} I."""
        if j < 0:
            return self.inverse().power(-j)
        R, B = Move.identity(), self
        while j:
            if j & 1:
                R = R * B
            B = B * B
            j >>= 1
        return R

    # --- the three regimes ---------------------------------------------------
    def regime(self) -> str:
        """'elliptic' | 'parabolic' | 'hyperbolic', from t_hat = tr^2/det."""
        th = self.trace() ** 2 * self.det().conj()        # tr^2/det (det a unit)
        if th.b == 0 and th.a in (0, 1, 2, 3):
            return "elliptic"
        if th.b == 0 and th.a == 4:
            return "parabolic"
        return "hyperbolic"

    def is_elliptic(self) -> bool:
        return self.regime() == "elliptic"

    def is_hyperbolic(self) -> bool:
        return self.regime() == "hyperbolic"

    # --- fixed slopes (the attractor / repeller of a hyperbolic move) --------
    def fixed_point_quadratic(self) -> tuple[Eis, Eis, Eis]:
        """The exact quadratic (A, B, C) with A z^2 + B z + C = 0 satisfied by the
        fixed slopes z = x:y: (c, d - a, -b)."""
        return (self.c, self.d - self.a, -self.b)

    def discriminant(self) -> Eis:
        """Delta = tr^2 - 4det = B^2 - 4AC (B=d-a, A=c, C=-b); the fixed slopes are
        (-B +- sqrt(Delta))/(2A)."""
        return self.trace() ** 2 - self.det() * 4

    def fixed_point_surd(self) -> tuple[Eis, Eis, Eis]:
        """The EXACT fixed slopes, as a quadratic surd over Z[omega]: (A, B, Delta)
        with z = (-B +- sqrt(Delta))/(2A), A = c, B = d - a. Size-minimal and exact
        at ANY curve size -- for a navigation move A, B are O(log p)-bit and Delta
        ~2 log p-bit (measured ~254 / ~506 bits at secp256k1). Fixed points are
        power-invariant, so a geodesic's axis is the surd of the PRIMITIVE move,
        never the exponentially larger powered one."""
        return (self.c, self.d - self.a, self.discriminant())

    def fixed_slopes(self, prec: int = 0) -> tuple:
        """The two fixed slopes to `prec` bits via mpmath (ARBITRARY precision, not
        Python float) -- correct at any size, incl. crypto scale; repeller first.
        prec = 0 auto-sizes to the surd. Returns a pair of mpmath.mpc. The exact,
        precision-free datum is fixed_point_surd()."""
        import mpmath as mp
        A, B, Dl = self.fixed_point_surd()
        need = 2 * max(x.a.bit_length() + x.b.bit_length()
                       for x in (A, B, Dl, self.c, self.d)) + 64
        with mp.workprec(max(prec, need)):
            w = mp.expjpi(mp.mpf(2) / 3)            # e^{2 pi i / 3}
            emb = lambda e: mp.mpc(e.a) + mp.mpc(e.b) * w
            Am, Bm = emb(A), emb(B)
            if Am == 0:                             # c = 0: a fixed point at infinity
                inf = mp.mpc(mp.inf)
                return (inf, inf) if Bm == 0 else (inf, emb(self.b) / Bm)
            disc = mp.sqrt(emb(Dl))
            s = disc if (Bm.conjugate() * disc).real >= 0 else -disc
            q = -(Bm + s) / 2                       # large-magnitude root factor
            Cm = emb(-self.b)
            z1, z2 = (mp.mpc(0), mp.mpc(0)) if q == 0 else (q / Am, Cm / q)
            cm, dm = emb(self.c), emb(self.d)
            if abs(cm * z1 + dm) > abs(cm * z2 + dm):   # repeller = smaller |c z + d|
                z1, z2 = z2, z1
            return (z1, z2)

    # --- misc ---------------------------------------------------------------
    def __eq__(self, o: object) -> bool:
        return (isinstance(o, Move)
                and (self.a, self.b, self.c, self.d) == (o.a, o.b, o.c, o.d))

    def __hash__(self) -> int:
        return hash((self.a, self.b, self.c, self.d))

    def __repr__(self) -> str:
        return (f"Move([[{self.a},{self.b}],[{self.c},{self.d}]], "
                f"{self.regime()}, det={self.det()})")


class Navigator:
    """A fold matrix whose first column, times the scale, is the current vector."""

    __slots__ = ("curve", "F", "scale")

    def __init__(self, curve: Curve | None, F: list[list[Eis]], scale: Eis = ONE):
        self.curve = curve
        self.F = F
        self.scale = scale

    @classmethod
    def at(cls, frame: Frame) -> "Navigator":
        """Start from an exact lattice frame."""
        if frame.s is None:
            raise ValueError("the identity has no lattice direction")
        return cls(frame.curve, frame.fold_matrix(), frame.s)

    def apply(self, move: Move) -> "Navigator":
        """Right-compose a move while retaining the scale of the carried basis."""
        return Navigator(self.curve, (Move.from_matrix(self.F) * move).matrix(), self.scale)

    @property
    def slope(self) -> tuple[Eis, Eis]:
        return self.F[0][0], self.F[1][0]

    def node(self) -> Frame:
        """Read the exact lattice frame from the current scaled column."""
        from .frame import Frame
        x, y = self.slope
        return Frame.from_vector(self.curve, self.scale * x, self.scale * y)

    def address(self) -> list[Eis]:
        return eis_canon.address(*self.slope)

    def det(self) -> Eis:
        return Move.from_matrix(self.F).det()

    def move_to(self, other: "Navigator") -> Move:
        """Align the fold matrices, keeping this navigator's scale."""
        return Move.from_matrix(self.F).inverse() * Move.from_matrix(other.F)

    def __eq__(self, other: object) -> bool:
        return (isinstance(other, Navigator) and self.curve is other.curve
                and self.F == other.F and self.scale == other.scale)

    def __hash__(self) -> int:
        return hash((Move.from_matrix(self.F), self.scale))

    def __repr__(self) -> str:
        return f"Navigator(slope={self.slope}, det={self.det()}, scale={self.scale})"
