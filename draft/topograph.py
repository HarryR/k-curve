"""Topograph: a point's lift placed in an Eisenstein tree, ordered by the
continued fraction of the node -- never by a scalar. Points sit in NORM RINGS
(Loeschian shells, constant norm); mu_6 / GLV rotates within a ring, the descent
crosses rings. Two placements, both dlog-free:

  Topograph2D     -- node = xi(x) alone; the pi_E-keyed nearest-division tree
                     parent = pi_E mod v, depth O(log_3 p); norm ring = N(xi x).
                     Recovers x up to sign (+-P share the node).
  AffineTopograph -- node = the slope (xi x : xi y); the CF tree of the pair
                     (parent = drop last CF digit). Recovers the full point, and
                     carries the GL_2(Z[omega]) Bianchi frame.
"""
from __future__ import annotations

from typing import TYPE_CHECKING, Optional

from . import eis_canon
from .base import Element
from .eisenstein import Eis, ZERO, ONE, UNITS, W
from .frame import Frame
from .navigation import Move

if TYPE_CHECKING:
    from .base import Point
    from .coordinate import Coordinate
    from .curve import Curve

# A 2x2 matrix over Z[omega]; a homogeneous slope (xi x : xi y) or None for O.
Mat2 = list[list[Eis]]
Slope = Optional[tuple[Eis, Eis]]


# --- the continued-fraction / Bianchi slope tree, over Eis -------------------
def cf_word(al: Eis, be: Eis) -> list[Eis]:
    qs = []
    while be != ZERO:
        q = al.round_div(be)
        qs.append(q)
        al, be = be, al - q * be
    return qs


def _matmul(A: Mat2, B: Mat2) -> Mat2:
    return [[A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
            [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]]]


def _fold(word: list[Eis]) -> Mat2:
    M = [[ONE, ZERO], [ZERO, ONE]]
    for q in word:
        M = _matmul(M, [[q, ONE], [ONE, ZERO]])
    return M


def _matinv(M: Mat2) -> Mat2:
    d = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    assert d in UNITS, d
    di = d.conj()                                   # unit inverse = conjugate
    return [[di * M[1][1], di * (-M[0][1])], [di * (-M[1][0]), di * M[0][0]]]


def frame(al: Eis, be: Eis) -> Mat2:
    """Bianchi fold in GL_2(Z[omega]): frame . (1:0) = (al:be)."""
    return _fold(cf_word(al, be))


def relative(A: Mat2, B: Mat2) -> Mat2:
    """T with A . T == B, for CF-fold frames A, B."""
    return _matmul(_matinv(A), B)


# --- the nearest-division descent (fixed numerator g; here g = pi_E) ---------
def descent_parent(v: Eis, g: Eis) -> tuple[Eis, Eis]:
    q = g.round_div(v)
    return g - q * v, q                             # g mod v, quotient


def descent_walk(v: Eis, g: Eis) -> tuple[list[Eis], list[Eis]]:
    node, trail, quos = v, [v], []
    while node.norm() > 1:
        node, q = descent_parent(node, g)
        trail.append(node)
        quos.append(q)
    return trail, quos


def is_admissible_digit(q: Eis) -> bool:
    """An interior CF / descent digit has N(q) >= 3 -- the forbidden central hole
    is exactly 0 and the six units (N <= 1) (cells.py, hexagonal Gauss-Kuzmin)."""
    return q.norm() >= 3


# ===========================================================================
# 4D: the slope (xi x : xi y) CF tree -- the full point
# ===========================================================================
class AffineTopograph(Element):
    """The slope (xi x : xi y) CF tree. Recovers the full point and carries the
    GL_2(Z[omega]) Bianchi frame.

    address() is the CANONICAL (prefix-closed) Eisenstein CF of the slope
    (draft/eis_canon.py), so parent()/child()/address() form a genuine rooted tree:
    every prefix of a node's word is the canonical word of its convergent. This is
    NOT the plain nearest-integer cf_word (which is only suffix-closed -- its
    convergents are not prefix-canonical); the module docstring in eis_canon
    explains the reversal + unit-untwist fix. Slope and point recovery (xy, fold,
    glv, frame) are unchanged."""

    def __init__(self, curve: "Curve", slope: Slope):
        self.curve = curve
        self.slope = slope          # (vx, vy) of Eis, homogeneous; None for O

    @classmethod
    def from_xy(cls, curve: "Curve", P: Point) -> "AffineTopograph":
        if P is None:
            return cls(curve, None)
        x, y = P
        return cls(curve, (curve.lift(x), curve.lift(y)))

    def topograph(self) -> "AffineTopograph":
        return self

    # native conversions: slope == the Coordinate lift; slope[0] == the x-node
    def coordinate(self) -> "Coordinate":
        if self.slope is None:
            return super().coordinate()
        from .coordinate import Coordinate
        return Coordinate(self.curve, self.slope)

    def topograph2d(self) -> "Topograph2D":
        return self.x_topograph()

    def xy(self) -> Point:
        if self.slope is None:
            return None
        vx, vy = self.slope
        return (self.curve.ev(vx), self.curve.ev(vy))

    # norm rings
    def shell(self) -> int:
        """The x norm ring N(xi x) -- preserved by mu_6 / GLV."""
        return self.slope[0].norm()

    def norm_y(self) -> int:
        return self.slope[1].norm()

    # the CF tree (canonical, prefix-closed -- see eis_canon)
    def address(self) -> list[Eis]:
        if self.slope is None:
            return []
        return eis_canon.address(self.slope[0], self.slope[1])

    def can_child(self, q: Eis) -> bool:
        """Is child(q) canonical? (append q keeps the prefix-closed word canonical)."""
        return eis_canon.child_ok(eis_canon._fold(self.address()), q, self.depth())

    def depth(self) -> int:
        return len(self.address())

    def _node_from_word(self, word: list[Eis]) -> "AffineTopograph":
        M = _fold(word)
        return AffineTopograph(self.curve, (M[0][0], M[1][0]))

    def parent(self) -> "AffineTopograph":
        word = self.address()
        return self if not word else self._node_from_word(word[:-1])

    def child(self, q: Eis) -> "AffineTopograph":
        return self._node_from_word(self.address() + [q])

    def walk_to_root(self) -> list["AffineTopograph"]:
        word = self.address()
        return [self._node_from_word(word[:k]) for k in range(len(word), -1, -1)]

    def fold_matrix(self) -> Mat2:
        """The Bianchi fold matrix in GL_2(Z[omega]); fold_matrix . (1:0) = the
        slope. Folds the canonical address, so it and the address are one word.
        (Projective -- the det is a unit; the faithful det=content view is
        .frame(), a first-class Frame.)"""
        return _fold(self.address())

    def relative_to(self, other: "AffineTopograph") -> Mat2:
        """The single T in GL_2(Z[omega]) with self.fold_matrix() . T == other's."""
        return relative(self.fold_matrix(), other.fold_matrix())

    # navigation as the GL_2(Z[omega]) group (see navigation.py)
    def move_to(self, other: "AffineTopograph") -> Move:
        """The navigation Move taking this node to `other` (self.apply(move) == other)."""
        return Move.from_matrix(self.relative_to(other))

    def apply(self, move: Move) -> "AffineTopograph":
        """Navigate by a Move: the node whose slope is read off self.fold_matrix()
        . move. ONE-SHOT: a slope node does not carry the full frame, so iterating
        apply does not compose (the fold is recomputed from the canonical address).
        To walk a geodesic, compose at the Move level and apply once --
        self.apply(move.power(j)) is the O(log j) fast-forward j steps along it."""
        M = _matmul(self.fold_matrix(), move.matrix())
        return AffineTopograph(self.curve, (M[0][0], M[1][0]))

    def navigator(self) -> "Navigator":
        """A frame-carrying cursor at this node, on which moves COMPOSE (for
        iterated / geodesic navigation). See Navigator."""
        return Navigator.at(self)

    # native CM symmetries (rotate the x-limb; stays in its norm ring)
    def glv(self) -> "AffineTopograph":
        if self.slope is None:
            return self
        vx, vy = self.slope
        return AffineTopograph(self.curve, (vx * W, vy))

    def negate(self) -> "AffineTopograph":
        if self.slope is None:
            return self
        vx, vy = self.slope
        return AffineTopograph(self.curve, (vx, -vy))

    def x_topograph(self) -> "Topograph2D":
        return Topograph2D(self.curve, self.slope[0])

    # one step up: the FAITHFUL frame (canonical direction word + exact scalar)
    def frame(self) -> Frame:
        """The faithful frame one step up: the canonical direction word plus the
        exact scalar s with slope = s * p (see frame.py). FAITHFUL -- the exact
        vector, hence the point, is recovered (frame.vector == this slope); the
        direction address is the same canonical word. The D_6 star and prefix
        tree navigation live there. Back via frame.topograph()."""
        if self.slope is None:
            return super().frame()
        return Frame.from_vector(self.curve, self.slope[0], self.slope[1])

    def __repr__(self) -> str:
        return f"AffineTopograph(slope={self.slope}, shell={self.shell() if self.slope else None})"


# ===========================================================================
# 2D: the x-coordinate alone in the pi_E-keyed norm-ring tree
# ===========================================================================
class Topograph2D:
    """xi(x) placed in the nearest-division tree with numerator pi_E. A node is a
    lattice point (a norm-ring member); the point is recovered only up to sign
    (+-P share x). Not a full Element -- it represents x (the +-P class), not (x, y).

    In the connection graph it is the FORGETFUL projection of the lift reps: reach
    it natively from Coordinate/AffineTopograph via .topograph2d() (it shares their
    xi(x)); the only exit back to a full point is .to_point(y), which supplies the
    sign/y this node does not carry."""

    def __init__(self, curve: "Curve", v: Eis):
        self.curve = curve
        self.v = v                  # xi(x), an Eis

    @classmethod
    def from_x(cls, curve: "Curve", x: int) -> "Topograph2D":
        return cls(curve, curve.lift(x))

    @classmethod
    def from_point(cls, curve: "Curve", P: tuple[int, int]) -> "Topograph2D":
        return cls(curve, curve.lift(P[0]))

    def x(self) -> int:
        return self.curve.ev(self.v)

    def shell(self) -> int:
        """The Loeschian norm ring N(xi x) this node lives on."""
        return self.v.norm()

    # the pi_E-keyed nearest-division tree (depth O(log_3 p))
    def parent(self) -> "Topograph2D":
        r, _ = descent_parent(self.v, self.curve.pi)
        return Topograph2D(self.curve, r)

    def walk_to_root(self) -> list["Topograph2D"]:
        trail, _ = descent_walk(self.v, self.curve.pi)
        return [Topograph2D(self.curve, w) for w in trail]

    def address(self) -> list[Eis]:
        _, quos = descent_walk(self.v, self.curve.pi)
        return quos

    def depth(self) -> int:
        return len(self.address())

    def _trail(self) -> list[Eis]:
        """Concrete descent nodes v -> ... -> unit root, then the formal root 0,
        so any two trails meet (at worst at 0)."""
        trail, _ = descent_walk(self.v, self.curve.pi)
        return trail + [ZERO]

    def lca(self, other: "Topograph2D") -> "Topograph2D":
        """Deepest common ancestor: the longest common tail of the two concrete
        descent trails (robust -- no CF-terminal ambiguity)."""
        tu, tv = self._trail(), other._trail()
        i, j, anc = len(tu) - 1, len(tv) - 1, ZERO
        while i >= 0 and j >= 0 and tu[i] == tv[j]:
            anc = tu[i]
            i -= 1
            j -= 1
        return Topograph2D(self.curve, anc)

    def join_path(self, other: "Topograph2D") -> list["Topograph2D"]:
        """The canonical walk self -> lca -> other over concrete descent nodes,
        O(log_3 p) long; endpoints exact, every step a parent/child edge."""
        tu, tv = self._trail(), other._trail()
        anc = self.lca(other).v
        iu = tu.index(anc)
        iv = tv.index(anc)
        nodes = tu[:iu + 1] + tv[:iv][::-1]
        return [Topograph2D(self.curve, w) for w in nodes]

    def glv(self) -> "Topograph2D":
        return Topograph2D(self.curve, self.v * W)

    def fan(self) -> list["Topograph2D"]:
        """The mu_6 fan: the six unit-multiples {u.v}, which all share one parent
        (parent is mu_6-invariant). This orbit is the GLV orbit of the node --
        the w-powers are x(P), x(phi P), x(phi^2 P); O(1), no enumeration."""
        return [Topograph2D(self.curve, u * self.v) for u in UNITS]

    def siblings(self) -> list["Topograph2D"]:
        """The fan minus this node (the co-children sharing its parent)."""
        return [s for s in self.fan() if s != self]

    def to_point(self, y: int) -> "Coordinate":
        """Promote to a full point given the y value (the sign 2D cannot see)."""
        return self.curve.point(self.x(), y)

    def __eq__(self, other: object) -> bool:
        return (isinstance(other, Topograph2D) and other.curve is self.curve
                and self.v == other.v)

    def __hash__(self) -> int:
        return hash((self.v.a, self.v.b))

    def __repr__(self) -> str:
        return f"Topograph2D(v={self.v}, shell={self.shell()}, depth={self.depth()})"


# ===========================================================================
# Iterated navigation: a cursor carrying its GL_2(Z[omega]) frame
# ===========================================================================
class Navigator:
    """A cursor in the Bianchi tree that carries its ACTUAL frame matrix, so moves
    COMPOSE: nav.apply(m).apply(m') == nav.apply(m * m'). (AffineTopograph is
    slope-only and recomputes its fold from the canonical address, so its apply is
    one-shot; Navigator keeps the matrix.) The tree node is read off the first
    column; the canonical address is computed on demand.

    Walking a geodesic generated by a hyperbolic move H is then either
    nav.apply(H) stepped repeatedly, or nav.apply(H.power(j)) in O(log j) moves --
    both give the same frame F . H^j."""

    __slots__ = ("curve", "F")

    def __init__(self, curve: "Curve", F: Mat2):
        self.curve = curve
        self.F = F                      # 2x2 over Z[omega], det a unit

    @classmethod
    def at(cls, node: "AffineTopograph") -> "Navigator":
        """Start at a slope node (its canonical fold matrix)."""
        return cls(node.curve, node.fold_matrix())

    def apply(self, move: Move) -> "Navigator":
        """Navigate by a Move -- composes (unlike AffineTopograph.apply)."""
        return Navigator(self.curve, _matmul(self.F, move.matrix()))

    @property
    def slope(self) -> tuple[Eis, Eis]:
        """The current tree node's slope (first column of the frame)."""
        return (self.F[0][0], self.F[1][0])

    def node(self) -> "AffineTopograph":
        """Read off the slope node (recanonicalises; drops the carried frame)."""
        return AffineTopograph(self.curve, self.slope)

    def address(self) -> list[Eis]:
        return self.node().address()

    def det(self) -> Eis:
        F = self.F
        return F[0][0] * F[1][1] - F[0][1] * F[1][0]

    def move_to(self, other: "Navigator") -> Move:
        """The Move T with self.apply(T) == other (exact, frame-level)."""
        return Move.from_matrix(relative(self.F, other.F))

    def __eq__(self, other: object) -> bool:
        return (isinstance(other, Navigator) and other.curve is self.curve
                and self.F == other.F)

    def __hash__(self) -> int:
        return hash((self.F[0][0], self.F[0][1], self.F[1][0], self.F[1][1]))

    def __repr__(self) -> str:
        return f"Navigator(slope={self.slope}, det={self.det()})"
