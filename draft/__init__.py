"""k-curves draft: one j=0 curve point in three dlog-free coordinate encodings.

Each representation encodes a point by its COORDINATES, lifted into Z[omega] on
the field side Z[omega]/(pi). They convert freely through the coordinates -- no
scalar, no group position, no discrete log anywhere.

    Coordinate       -- the lift (xi x, xi y)
    Net              -- the point's own elliptic net (algebraic sigma) W_k
    Frame            -- the exact Eisenstein lift as a direction word and scale

Shared CM symmetries that need no scalar: glv (phi = [omega], (x,y)->(beta x,y))
and negate ((x,y)->(x,-y)).

    >>> from draft import Curve
    >>> E = Curve.named("secp256k1")
    >>> P = E.generator()
    >>> P.net().xy() == P.xy() == P.frame().xy()
    True
    >>> P.frame().address()             # projective CF address
    >>> P.glv().xy()                     # (beta x, y), same in every rep
"""
from .eisenstein import Eis, W, eis_gcd
from .curve import Curve, Twist, j0_order, eisenstein_prime
from .coordinate import Coordinate
from .net import Net
from .topograph import AffineTopograph, Topograph2D
from .frame import Frame
from .navigation import Move, Navigator
from .base import Element
from .family import Family, BN254, BLS12_381
from .torus import Z12, Torus
from .hurwitz import Hurwitz, HURWITZ_UNITS, OrientedMetrics
from .cell import LatticeAction, StarProfile, cell_symmetries
from .chord import Chord, alignment
from .chord_frame import ChordFrame, ChordState, Line
from .chord_chart import ChordChart
from .motion import Motion
from .tangent_walk import TangentWalk
from .tangent_frame import TangentFrame
from .companion import CompanionPair, PairMotion
from .cover import CoverState, EisensteinCover
from .cover_map import CoverPointMap, PointTransfer
from .carry_frame import CarryFrame
from .chord_motion import ChordMotion
from .gauss import Zi, GaussFrame
from .extension import Fq, ExtensionCurve, division_polynomial
from .quarter_turn import QuarterTurnTwist
from .symplectic import TorsionNavigator, embedding_degree
from .cmtrace import CMTrace, XTRModes, XTRTrace
from .scalar import ScalarField, destructure, DESTRUCTORS

__all__ = ["Eis", "W", "eis_gcd", "Curve", "Twist", "Coordinate", "Net",
           "AffineTopograph", "Topograph2D", "Navigator", "Frame", "Move", "Element",
           "Family", "BN254", "BLS12_381", "Z12", "Torus", "Hurwitz", "HURWITZ_UNITS",
           "OrientedMetrics", "Chord", "ChordFrame", "ChordChart", "Motion", "ChordMotion", "ChordState", "Line", "alignment", "LatticeAction", "StarProfile", "cell_symmetries", "Zi", "GaussFrame",
           "Fq", "ExtensionCurve", "QuarterTurnTwist", "division_polynomial",
           "TorsionNavigator", "embedding_degree", "CMTrace", "XTRTrace", "XTRModes",
           "TangentWalk", "TangentFrame", "CompanionPair", "PairMotion", "CoverState", "EisensteinCover", "CarryFrame", "ScalarField", "destructure", "DESTRUCTORS",
           "CoverPointMap", "PointTransfer", "j0_order", "eisenstein_prime"]
