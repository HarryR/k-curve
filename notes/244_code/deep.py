"""Dimension floors for the full-width, all-middle-zero CM test in notes 241-243."""
from __future__ import annotations

import sys
from argparse import ArgumentParser
from math import isqrt
from pathlib import Path
from typing import NamedTuple

if __package__:
    from .midpoint import plan
    from .reduction import ceil_root
else:
    if __name__ == "__main__":
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from midpoint import plan
    from reduction import ceil_root

from summary import deep_group, shape
from windows import log_ceiling, schedule
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"242_code"))
from damping import block_mass, budget


class Floor(NamedTuple):
    bits: int
    quotients: int
    width: int
    mass_bits: int
    window_bits: int
    grids: int
    old_steps: int
    new_steps: int
    old_dimension: int
    new_dimension: int


def floor(bits: int) -> Floor:
    par = shape(bits, 2)
    group = deep_group(bits)
    if group is None:
        raise ValueError("no guaranteed long quotient")
    d = group.quotients
    width = 0
    while 8*par.a*par.B**(width+1) <= 1 << (bits-2):
        width += 1
    # At least B labels must be reachable by a pair in [-sqrt(H),sqrt(H)]².
    radius = ceil_root(par.B)//2
    length = radius**2+1
    lengths = (1, 1)+(length,)*(2*par.g)
    dims = (width, 3*d)+(4*d,)*par.g+(2*d,)*par.g
    mass = block_mass(lengths, dims)
    mass_bits = log_ceiling(mass)
    # Lower envelopes only. The auxiliary prime is odd and at least three.
    window_bits = budget(lengths, 8+2*log_ceiling(3), mass, 3).eta_bits
    old = schedule((1,)*d, window_bits, mass_bits)
    grid = plan(d, 16*(old.damping_nodes-1), mass_bits)
    # W_next >= W^(3/5). Test by integer powers against the largest default target.
    limit = isqrt(4*41**5)+1
    steps = 0
    while (2*grid.box)**(3**steps) > limit**(5**steps):
        steps += 1
    base = width+(6*par.g+3)*d
    return Floor(bits, d, width, mass_bits, window_bits, grid.nodes,
                 old.steps, steps, base+old.added_dimension, base+2*d*steps)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("bits", nargs="+", type=int)
    print(*Floor._fields)
    for b in parser.parse_args().bits:
        print(*floor(b))
