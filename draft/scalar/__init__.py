"""Scalar-field destructuring: ways to take apart an element of F_ell = Z/#E.

Both a point and a scalar land in the one shared frame (notes 11-12); the scalar
side is where the many decompositions live, because F_ell carries two group laws at
once. This subpackage is the destructor SET -- one function per decomposition, each
of uniform signature (ScalarField, x) so it applies identically to a scalar and to a
point's scalar labels.

    >>> from draft import Curve
    >>> from draft.scalar import ScalarField, destructure
    >>> E = Curve.toy(79, 3)                 # #E = 97 prime
    >>> F = ScalarField.from_curve(E)
    >>> destructure(F, 7)                    # a feature row for the coupling explorer
"""
from .field import ScalarField
from .destructors import (
    DESTRUCTORS,
    Cycle,
    Involution,
    Tower,
    cf_address,
    characters,
    destructure,
    glv_digits,
    involutions,
    psl2_cycle,
    tower_digits,
)

__all__ = [
    "ScalarField",
    "DESTRUCTORS",
    "destructure",
    "glv_digits",
    "cf_address",
    "characters",
    "tower_digits",
    "involutions",
    "psl2_cycle",
    "Tower",
    "Involution",
    "Cycle",
]
