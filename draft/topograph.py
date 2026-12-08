"""The x-only Eisenstein descent tree; full lifts are represented by Frame."""
from __future__ import annotations

from typing import TYPE_CHECKING

from .eisenstein import Eis, ZERO, ONE, UNITS, W
from .frame import Frame
from .navigation import Navigator

if TYPE_CHECKING:
    from .coordinate import Coordinate
    from .curve import Curve

# A 2x2 matrix over Z[omega].
Mat2 = list[list[Eis]]
AffineTopograph = Frame  # Compatibility name for the exact frame.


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
# 2D: the x-coordinate alone in the pi_E-keyed norm-ring tree
# ===========================================================================
class Topograph2D:
    """xi(x) placed in the nearest-division tree with numerator pi_E. A node is a
    lattice point (a norm-ring member); the point is recovered only up to sign
    (+-P share x). Not a full Element -- it represents x (the +-P class), not (x, y).

    In the connection graph it is the FORGETFUL projection of the lift reps: reach
    it natively from Coordinate/Frame via .topograph2d() (it shares their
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
