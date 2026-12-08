"""k-curves draft: one j=0 curve point in three dlog-free coordinate encodings.

Each representation encodes a point by its COORDINATES, lifted into Z[omega] on
the field side Z[omega]/(pi). They convert freely through the coordinates -- no
scalar, no group position, no discrete log anywhere.

    Coordinate       -- the lift (xi x, xi y)
    Net              -- the point's own elliptic net (algebraic sigma) W_k
    AffineTopograph  -- the lift placed in the Eisenstein CF tree; parent/child
                        is the continued fraction of the node, not any scalar

Shared CM symmetries that need no scalar: glv (phi = [omega], (x,y)->(beta x,y))
and negate ((x,y)->(x,-y)).

    >>> from draft import Curve
    >>> E = Curve.named("secp256k1")
    >>> P = E.generator()
    >>> P.net().xy() == P.xy() == P.topograph().xy()
    True
    >>> P.topograph().address()          # scalar-free CF address
    >>> P.glv().xy()                     # (beta x, y), same in every rep
"""
from .eisenstein import Eis, W, eis_gcd
from .curve import Curve, Twist, j0_order, eisenstein_prime
from .coordinate import Coordinate
from .net import Net
from .topograph import AffineTopograph, Topograph2D, Navigator
from .frame import Frame
from .navigation import Move
from .base import Element
from .family import Family, BN254, BLS12_381
from .torus import Z12, Torus
from .gauss import Zi, GaussFrame
from .extension import Fq, ExtensionCurve, division_polynomial
from .symplectic import TorsionNavigator, embedding_degree
from .cmtrace import CMTrace
from .scalar import ScalarField, destructure, DESTRUCTORS

__all__ = ["Eis", "W", "eis_gcd", "Curve", "Twist", "Coordinate", "Net",
           "AffineTopograph", "Topograph2D", "Navigator", "Frame", "Move", "Element",
           "Family", "BN254", "BLS12_381", "Z12", "Torus", "Zi", "GaussFrame",
           "Fq", "ExtensionCurve", "division_polynomial",
           "TorsionNavigator", "embedding_degree", "CMTrace",
           "ScalarField", "destructure", "DESTRUCTORS",
           "j0_order", "eisenstein_prime"]
