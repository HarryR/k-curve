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
from .orders import OrderFactors
from .curve import Curve, Twist, j0_order, eisenstein_prime, frobenius_from_orders
from .coordinate import Coordinate
from .coordinate_response import CoordinateResponse
from .conic_frame import ConicFrame
from .conic_motion import ConicMotion
from .sextic_tour import SexticTour, SexticQuotient
from .jet_alignment import JetAlignment
from .net import Net
from .topograph import AffineTopograph, Topograph2D
from .frame import Frame
from .navigation import Move, Navigator
from .base import Element
from .family import Family, BN254, BLS12_381
from .toy_pairing import ToyPairing
from .torus import Z12, Torus
from .hurwitz import Hurwitz, HURWITZ_UNITS, OrientedMetrics
from .cell import LatticeAction, StarProfile, cell_symmetries
from .chord import Chord, alignment
from .chord_response import ChordResponse
from .chord_transport import chord_scale, chord_transport, chord_power
from .principal_log import principal_log, loop_residue
from .phase_line import PhaseLine
from .chord_frame import ChordFrame, ChordState, Line
from .chord_chart import ChordChart
from .motion import Motion
from .tangent_walk import TangentWalk
from .tangent_frame import TangentFrame
from .translation_spectrum import TranslationSpectrum
from .k1_phase import K1Phase
from .companion import CompanionPair, PairMotion
from .point_action import ActionGraph, PointAction
from .cover import CoverRoute, CoverScalar, CoverState, EisensteinCover, PointTransfer, SeededWalk
from .affine_jet import AffineJet, FormalJet
from .tangent_calibration import TangentCalibration, tangent_coordinates
from .jet_cover import JetCover
from .jet_algebra import JetAlgebra
from .jet_line import JetLine, affine_step, straight_starts
from .jet_differences import difference_levels, jet_differences, observed_multiplier
from .motion_normal import motion_normal, walk_separation
from .motion_probe import affine_probe, jet_probe
from .cover_map import CoverPointMap
from .carry_frame import CarryFrame
from .chord_motion import ChordMotion
from .gauss import Zi, GaussFrame
from .extension import Fq, ExtensionCurve, division_polynomial
from .quarter_turn import QuarterTurnTwist
from .symplectic import TorsionNavigator, embedding_degree
from .cmtrace import CMTrace, XTRModes, XTRTrace
from .scalar_plane import ScalarPlane, exceptional_anchors, separating_anchor
from .plane_lift import PlaneLift
from .plane_witt import PlaneWitt
from .full_witt_plane import FullWittPlane
from .witt_action import WittAction
from .scalar import ScalarField, destructure, DESTRUCTORS

__all__ = ["Eis", "W", "eis_gcd", "Curve", "OrderFactors", "Twist", "Coordinate", "CoordinateResponse", "ConicFrame", "ConicMotion", "SexticTour", "SexticQuotient", "JetAlignment", "Net",
           "AffineTopograph", "Topograph2D", "Navigator", "Frame", "Move", "Element",
           "Family", "ToyPairing", "BN254", "BLS12_381", "Z12", "Torus", "Hurwitz", "HURWITZ_UNITS",
           "OrientedMetrics", "Chord", "ChordResponse", "chord_scale", "chord_transport", "chord_power", "principal_log", "loop_residue", "PhaseLine", "ChordFrame", "ChordChart", "Motion", "ChordMotion", "ChordState", "Line", "alignment", "LatticeAction", "StarProfile", "cell_symmetries", "Zi", "GaussFrame",
           "Fq", "ExtensionCurve", "QuarterTurnTwist", "division_polynomial",
           "TorsionNavigator", "embedding_degree", "CMTrace", "XTRTrace", "XTRModes",
           "TangentWalk", "TangentFrame", "K1Phase", "CompanionPair", "PairMotion", "PointAction", "ActionGraph", "CoverState", "EisensteinCover", "CarryFrame", "ScalarPlane", "PlaneLift", "PlaneWitt", "FullWittPlane", "WittAction", "exceptional_anchors", "separating_anchor", "ScalarField", "destructure", "DESTRUCTORS",
           "TangentCalibration", "tangent_coordinates", "AffineJet", "FormalJet", "JetCover", "JetAlgebra", "JetLine", "affine_step", "straight_starts", "difference_levels", "jet_differences", "observed_multiplier", "motion_normal", "walk_separation", "affine_probe", "jet_probe", "CoverPointMap", "CoverRoute", "CoverScalar", "PointTransfer", "SeededWalk", "j0_order", "eisenstein_prime",
           "frobenius_from_orders", "TranslationSpectrum"]
