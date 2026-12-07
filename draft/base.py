"""Shared element interface. Every representation encodes one curve point by its
COORDINATES; they agree on .xy() (the ground truth), convert through it, and carry
the two coordinate-native CM symmetries (GLV, negation). No scalar, no position,
no group law appears."""
from __future__ import annotations

from typing import TYPE_CHECKING, Callable, Optional

if TYPE_CHECKING:
    from .coordinate import Coordinate
    from .curve import Curve
    from .frame import Frame
    from .net import Net
    from .topograph import AffineTopograph, Topograph2D

# A curve point: the affine coordinates (x, y), or None for the identity O.
Point = Optional[tuple[int, int]]


class Element:
    curve: "Curve" = None

    # ---- ground truth ------------------------------------------------------
    def xy(self) -> Point:
        raise NotImplementedError

    def is_identity(self) -> bool:
        return self.xy() is None

    # ---- conversions (all through the coordinates -- dlog-free) ------------
    def coordinate(self) -> "Coordinate":
        from .coordinate import Coordinate
        return Coordinate.from_xy(self.curve, self.xy())

    def net(self) -> "Net":
        from .net import Net
        return Net.from_xy(self.curve, self.xy())

    def topograph(self) -> "AffineTopograph":
        from .topograph import AffineTopograph
        return AffineTopograph.from_xy(self.curve, self.xy())

    def frame(self) -> "Frame":
        """The faithful frame (direction word + exact scalar) one step up from the
        slope. A lift-family member; the lift reps override this to pass the lift
        natively."""
        from .frame import Frame
        return Frame.from_xy(self.curve, self.xy())

    def topograph2d(self) -> "Topograph2D":
        """The x-only pi_E-descent node (Topograph2D). A FORGETFUL edge: it keeps
        only xi(x), i.e. the +-P class; the exit back to a full point is
        Topograph2D.to_point(y). Generic version goes through the field; the lift
        reps override it to pass xi(x) natively."""
        from .topograph import Topograph2D
        P = self.xy()
        if P is None:
            raise ValueError("no x-descent node for the identity")
        return Topograph2D.from_point(self.curve, P)

    # ---- the two coordinate-native CM symmetries ---------------------------
    def _apply_xy(self, f: Callable[[tuple[int, int]], Point]) -> "Element":
        P = self.xy()
        Q = None if P is None else f(P)
        return type(self).from_xy(self.curve, Q)

    def glv(self) -> "Element":
        """phi = [omega]: (x, y) -> (beta x, y)."""
        p, beta = self.curve.p, self.curve.beta
        return self._apply_xy(lambda P: ((beta * P[0]) % p, P[1]))

    def negate(self) -> "Element":
        """[-1]: (x, y) -> (x, -y)."""
        p = self.curve.p
        return self._apply_xy(lambda P: (P[0], (-P[1]) % p))

    def __neg__(self) -> "Element":
        return self.negate()

    # ---- equality by the underlying point ----------------------------------
    def __eq__(self, other: object):
        if not isinstance(other, Element) or other.curve is not self.curve:
            return NotImplemented
        return self.xy() == other.xy()

    def __hash__(self) -> int:
        return hash(self.xy())
