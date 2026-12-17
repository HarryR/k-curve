"""A sufficient condition for the full low-energy box in a middle slope group."""
from __future__ import annotations

from math import isqrt
from typing import NamedTuple

if __package__:
    from .frequencies import Group
else:
    from frequencies import Group
from groups import ceil_div
from manuscript import ceil_root


class Witness(NamedTuple):
    quotients: int
    top_digit: int
    max_angle: int
    max_exponent: int


def full_box(group: Group) -> Witness | None:
    """Fix the tops, leave the scalar sphere untouched and allow energy up to 2H per level."""
    r = group.parts.count(0)
    if r < 2 or any(p not in (None, 0) for p in group.parts):
        return None
    K = group.term.bounds.cutoff
    params = group.plan.sphere.params
    B, Y = params.B, params.Y
    s = 1+ceil_div(4*K, B**2*Y**2)
    low = (1+isqrt(B-1))*ceil_root(2*max(group.shell_bounds))
    high = s*Y**2+low*((Y**2-1)//(B-1))
    if r*(1+s*s) > group.top_bound or r*high > K:
        return None
    return Witness(r, s, high, r*high)
