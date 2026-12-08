"""The faithful frame: the exact vector one step up from its direction.

A nonzero vector v = (v0, v1) in R^2 (R = Z[omega]) has a DIRECTION [v] in
P^1(R) -- where the mu_6 star and the canonical prefix-closed CF tree live
(eis_canon) -- but projectivising to the direction forgets the vector's content
gcd(v0, v1). The faithful datum keeps everything:

    v  <->  (W, s)      W = canonical direction word,   s in R\\{0} the exact scalar,

with v = s * p(W), p(W) the canonical primitive first column of the fold of W.
Nothing is lost: v, hence the point, is recovered as s * p(W).

Concretely, with fold(W) = [[A,B],[C,D]] (p = (A,C) the current convergent, r =
(B,D) the previous) and delta = det fold(W) = (-1)^len(W):

    s = delta^{-1} . det(v, r) = delta . (v0*D - v1*B),      v = (s*A, s*C).

The 8-integer realisation is the determinant-s frame M = [v | delta^{-1} r], whose
first column is v exactly and whose determinant is s (the content generator);
det s a unit <=> v primitive.

Structure (a rooted FOREST -- one copy of the canonical direction tree per scalar):
  * PREFIX navigation keeps s fixed: parent(W, s) = (W[:-1], s); in vectors the
    child is s*p and its parent is s*r (the previous convergent, same scale). Each
    tree's root is the empty word, the exact vector (s, 0).
  * the D_6 = S_3 x Z_2 STAR moves between trees: it acts as (x, s) -> (g x,
    eps(g,x) s), permuting the direction and twisting the scalar by a unit
    eps(g,x) (e.g. tau^3 = -I fixes the direction but sends s -> -s). We realise a
    star move by applying the integer map to the exact vector and re-encoding.

Settled with an expert (two rounds) from the pure-ring question in
draft/notes/ -- the content is a single scalar (no tower); the self-tensor
R (x) R is the conductor-pi order (not a PID), so this faithful decomposition does
not lift one ring level further.
"""
from __future__ import annotations

from typing import TYPE_CHECKING, Optional

from . import eis_canon
from .base import Element, Point
from .eisenstein import Eis, UNITS, W, eis_gcd
from .navigation import Move, Navigator

if TYPE_CHECKING:
    from .coordinate import Coordinate
    from .curve import Curve
    from .topograph import Topograph2D

Slope = tuple[Eis, Eis]
Fold = tuple[Eis, Eis, Eis, Eis]


class Frame(Element):
    """A faithful frame: canonical direction word W + exact scalar s, v = s*p(W).

    A lifted point uses the exact vector (xi x, xi y). The direction word
    and scale support the prefix tree and D_6 action on lattice vectors.
    """

    __slots__ = ("curve", "word", "s")

    def __init__(self, curve: Optional["Curve"],
                 word: Optional[list[Eis]], s: Optional[Eis]):
        self.curve = curve
        self.word = word          # canonical direction word (eis_canon); None = identity
        self.s = s                # exact scalar; v = s * p(word); None = identity

    # --- construction -------------------------------------------------------
    @classmethod
    def from_vector(cls, curve: Optional["Curve"], v0: Eis, v1: Eis) -> "Frame":
        """The faithful frame of an EXACT vector (v0, v1): canonical direction
        word of its primitive part + the exact scalar s with v = s*p. O(log N(v))
        (one canonical fold). Nothing is forgotten -- .vector returns (v0, v1)."""
        g = eis_gcd(v0, v1)
        W = eis_canon.address(v0 / g, v1 / g)      # canonical word of the direction
        _, B, _, D = eis_canon._fold(W)            # r = (B, D) previous convergent
        delta = Eis((-1) ** len(W))                # det fold(W) = (-1)^len
        s = delta * (v0 * D - v1 * B)              # s = delta^{-1} det(v, r); v = s*p
        return cls(curve, W, s)

    @classmethod
    def from_xy(cls, curve: "Curve", P: Point) -> "Frame":
        """The frame of a curve point (x, y): lift, then from_vector. None = O."""
        if P is None:
            return cls(curve, None, None)
        return cls.from_vector(curve, curve.lift(P[0]), curve.lift(P[1]))

    @classmethod
    def line_frame(cls, curve: "Curve", ell: int, r: int) -> "Frame":
        """The frame of an EIGENSPACE (not an individual point): the annihilator
        ideal I_r = (ell, pi - r) of any ell-torsion point whose Frobenius
        eigenvalue is r. Requires ell != p split with Frobenius eigenvalues
        distinct mod ell (then E[ell] is free rank one over Z[omega]/ell). The
        content scalar .s generates the degree-one prime of Z[omega] acting
        trivially on that line; .line_eigenvalue reads the CM eigenvalue lambda_r
        (phi = [omega] acts as [lambda_r] there) with NO eigenline discrete log.
        Framing an individual point within the line is a separate, dlog task."""
        return cls.from_vector(curve, Eis(ell), curve.pi - Eis(r))

    def line_eigenvalue(self) -> int:
        """For a line_frame (content ideal (s) a degree-one prime over ell =
        N(s)): the unique lambda in F_ell with omega - lambda in (s) -- i.e.
        phi = [omega] acts as [lambda] on that eigenline. From s = c + d*omega:
        lambda = -c / d mod ell (polylog; d is a unit mod ell for a split prime)."""
        ell = self.s.norm()
        return (-self.s.a) * pow(self.s.b % ell, -1, ell) % ell

    # --- reading ------------------------------------------------------------
    def fold(self) -> Fold:
        return eis_canon._fold(self.word)

    def address(self) -> list[Eis]:
        """Read the canonical continued-fraction word."""
        return [] if self.word is None else self.word.copy()

    def fold_matrix(self) -> list[list[Eis]]:
        """The unit-determinant fold of the direction word."""
        a, b, c, d = eis_canon._fold(self.address())
        return [[a, b], [c, d]]

    def navigator(self) -> Navigator:
        return Navigator.at(self)

    def move_to(self, other: "Frame") -> Move:
        """Move to the other's direction while retaining this frame's scale."""
        return self.navigator().move_to(other.navigator())

    def relative_to(self, other: "Frame") -> list[list[Eis]]:
        return self.move_to(other).matrix()

    def apply(self, move: Move) -> "Frame":
        """Apply a lattice move and read the exact frame at the resulting vector."""
        return self if self.word is None else self.navigator().apply(move).node()

    @property
    def delta(self) -> Eis:
        """det fold(word) = (-1)^len(word) (its own inverse)."""
        return Eis((-1) ** len(self.word))

    @property
    def slope(self) -> Slope:
        """The canonical primitive direction p = (A, C) in P^1(R)."""
        A, _, C, _ = self.fold()
        return (A, C)

    @property
    def neighbour(self) -> Slope:
        """The previous convergent r = (B, D) (primitive Farey neighbour)."""
        _, B, _, D = self.fold()
        return (B, D)

    @property
    def vector(self) -> Slope:
        """The EXACT vector v = s * p -- faithful (recovers (v0, v1))."""
        A, _, C, _ = self.fold()
        return (self.s * A, self.s * C)

    def matrix(self) -> Fold:
        """The determinant-s frame [v | delta^{-1} r] = (A', B', C', D'): first
        column v exact, determinant s (the content generator)."""
        A, B, C, D = self.fold()
        d = self.delta
        return (self.s * A, d * B, self.s * C, d * D)

    @property
    def coeffs(self) -> tuple[int, ...]:
        """The 8 integers of the determinant-s frame (columns v and delta^{-1} r)."""
        A, B, C, D = self.matrix()
        return (A.a, A.b, B.a, B.b, C.a, C.b, D.a, D.b)

    def det(self) -> Eis:
        """Determinant of the faithful frame = s, a generator of the content ideal."""
        return self.s

    def is_primitive(self) -> bool:
        """v is primitive (content a unit) iff the scalar is a unit."""
        return self.s in UNITS

    def evaluate(self, alpha: Eis) -> Slope:
        """Evaluate the exact vector in R/(alpha): the ONE-WAY bridge from the
        forest to a shifted quotient (the fold reduced mod the ideal), returning
        (v0 mod alpha, v1 mod alpha). This descends -- unlike the parent map,
        which does not (a residue pair does not determine its parent's residue).
        And by comaximality (1 = m - (m-1)) the mod-m residue alone determines
        nothing here: it is the exact (word, scalar) that fixes this image, and
        the image is the coordinate's class, not a position. See
        notes/05_torus-frame-unification.md."""
        if self.word is None:
            raise ValueError("the identity has no vector to evaluate")
        v0, v1 = self.vector
        return (v0 % alpha, v1 % alpha)

    def xy(self) -> Point:
        """Recover a point from the exact vector, or raise if it lies off the curve."""
        if self.word is None:
            return None
        if self.curve is None:
            raise ValueError("no curve attached to this frame")
        v0, v1 = self.vector
        xy = (self.curve.ev(v0), self.curve.ev(v1))
        if not self.curve.on_curve(xy):
            raise ValueError("frame does not encode a point on this curve")
        return xy

    # --- native conversions within the lift family (no field round-trip) ----
    def frame(self) -> "Frame":
        return self

    def coordinate(self) -> "Coordinate":
        from .coordinate import Coordinate
        self.xy()
        return Coordinate(self.curve, None if self.word is None else self.vector)

    def shell(self) -> int:
        return self.vector[0].norm()

    def norm_y(self) -> int:
        return self.vector[1].norm()

    def topograph2d(self) -> "Topograph2D":
        if self.word is None:
            raise ValueError("no x-descent node for the identity")
        from .topograph import Topograph2D
        return Topograph2D(self.curve, self.vector[0])

    x_topograph = topograph2d

    # --- prefix navigation: same tree, s fixed ------------------------------
    # Measured CF/frame-depth law (draft/notes/50). from_vector(v) builds a canonical word
    # of length Theta(log N(v)): typically ~0.49 log N (complex-CF Levy constant ~2.04),
    # and at most log N / log(2+sqrt 3) + O(1) -- the inverse regulator of Q(sqrt 3) (the
    # slowest canonical digit grows as the Pell unit eps = 2+sqrt 3; cf. notes 24, 49).
    _LOG_EPS = 1.3169578969248166        # log(2 + sqrt 3) = regulator of Q(sqrt 3)

    def depth(self) -> int:
        return 0 if self.word is None else len(self.word)

    @staticmethod
    def depth_bound(norm: int) -> int:
        """Worst-case canonical-word length for a direction of norm `norm`:
        floor(log(norm) / log(2+sqrt 3)) + 1 (draft/notes/50). Every
        Frame.from_vector(v) satisfies depth() <= depth_bound(N(v's primitive part)) -- the
        O(log N) encoding bound, with constant the inverse regulator of Q(sqrt 3)."""
        import math
        return 1 if norm <= 1 else int(math.log(norm) / Frame._LOG_EPS) + 1

    def parent(self) -> "Frame":
        """Drop the last digit (same scalar). Vector s*p -> s*r (prev convergent)."""
        if not self.word:
            return self
        return Frame(self.curve, self.word[:-1], self.s)

    def child(self, q: Eis) -> "Frame":
        """Append a canonical digit q (same scalar). Use can_child to check q."""
        return Frame(self.curve, self.word + [q], self.s)

    def can_child(self, q: Eis) -> bool:
        return eis_canon.child_ok(self.fold(), q, self.depth())

    def walk_to_root(self) -> list["Frame"]:
        """Down to the tree root (the empty word, exact vector (s, 0))."""
        if self.word is None:
            return [self]
        return [Frame(self.curve, self.word[:k], self.s)
                for k in range(len(self.word), -1, -1)]

    # --- the D_6 star: (x, s) -> (g x, eps(g,x) s), via re-encoding ----------
    def _apply(self, g00: int, g01: int, g10: int, g11: int) -> "Frame":
        if self.word is None:
            return self
        v0, v1 = self.vector
        return Frame.from_vector(self.curve, g00 * v0 + g01 * v1, g10 * v0 + g11 * v1)

    def tau(self) -> "Frame":
        """tau = x(-omega), order 6 on the direction (tau^3 = -I flips the scalar)."""
        return self._apply(0, 1, -1, 1)

    def tau2(self) -> "Frame":
        return self._apply(-1, 1, -1, 0)

    def sigma1(self) -> "Frame":
        """Reciprocal: swap the coordinates."""
        return self._apply(0, 1, 1, 0)

    def sigma2(self) -> "Frame":
        """Complement (= sigma_1 . tau)."""
        return self._apply(-1, 1, 0, 1)

    def sigma3(self) -> "Frame":
        """Mirror (= tau . sigma_1)."""
        return self._apply(1, 0, 1, -1)

    def neg(self) -> "Frame":
        """Negation = tau^3 = -I: same direction, scalar s -> -s."""
        if self.word is None:
            return self
        return Frame(self.curve, self.word, -self.s)

    # --- curve CM action (slope-plane mu_6 / GLV), for interop --------------
    def glv(self) -> "Frame":
        """phi = [omega]: xi x -> omega.xi x (scale the first coordinate by omega)."""
        if self.word is None:
            return self
        v0, v1 = self.vector
        return Frame.from_vector(self.curve, v0 * W, v1)

    def negate(self) -> "Frame":
        """[-1]: xi y -> -xi y (negate the second coordinate)."""
        return self._apply(1, 0, 0, -1)

    # --- misc ---------------------------------------------------------------
    def __eq__(self, other: object) -> bool:
        return (isinstance(other, Frame) and other.curve is self.curve
                and self.word == other.word and self.s == other.s)

    def __hash__(self) -> int:
        return hash((tuple(self.word) if self.word is not None else None, self.s))

    def __repr__(self) -> str:
        return f"Frame(word={self.word}, s={self.s})"
