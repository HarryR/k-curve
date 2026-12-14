"""Oriented chord transport in a fixed pencil, including its fold (note 179)."""
from .chord_response import ChordResponse
from .eisenstein import Eis


def chord_scale(curve, P, Q):
    """Derivative of the selected local coordinate in invariant tangent units.

    Use slope, reciprocal slope at its poles, and signed slope derivative
    at the fold. The last choice requires the oriented point.
    """
    if Q is None:
        raise ValueError("finite anchor required")
    if P is None:
        return curve.p-1
    r = ChordResponse.at(curve, P, Q)
    return r.linear or (2*r.quadratic) % curve.p


def chord_transport(curve, Q, start, end, differential=1):
    """Endpoint quotient times the supplied invariant differential multiplier."""
    return (differential * chord_scale(curve, end, Q)
            * pow(chord_scale(curve, start, Q), -1, curve.p)) % curve.p


def chord_power(curve, Q, start, linear, offset=None, steps=1):
    """Return (end, coordinate derivative) for repeated P -> [linear]P + offset.

    The exact CM command must be supplied, since its point and tangent
    actions are evaluated in different residue fields.
    """
    if steps < 0:
        raise ValueError("nonnegative step count required")
    if isinstance(linear, int):
        linear = Eis(linear)
    n = curve.order
    a = curve.scalar_ev(linear)
    power = pow(a, steps, n)
    total = steps % n if a == 1 else (power-1)*pow(a-1, -1, n) % n
    end = curve.add(curve.mul(power, start), curve.mul(total, offset))
    differential = pow(curve.ev(linear), steps, curve.p)
    return end, chord_transport(curve, Q, start, end, differential)
