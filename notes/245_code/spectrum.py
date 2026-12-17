"""Reprice folded phases and bound Fourier support from the actual radial periods."""
from __future__ import annotations

import csv
import sys
from argparse import ArgumentParser
from math import gcd, prod
from pathlib import Path
from typing import Iterator, NamedTuple

NOTES = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from folding import cases
from blocks import BlockGroup, Trial, cost, mixed_plan, models
from damping import block_mass, budget
from frequencies import compact, lengths
from nets import Vector
from shells import Shell, shell_tables

sys.path.insert(0, str(NOTES/"244_code"))
from midpoint import plan as grid_plan
from reduction import reduce_box
from audit import intervals, prime_cap
from windows import log_ceiling, schedule


def shift_floor(periods: Vector, dims: Vector, reflections: int) -> int:
    """Lower bound for |im(H(a+1)-H(a))|, losing at most two bits per odd angle."""
    if min(periods) <= 0 or min(dims) < 0 or reflections < 0:
        raise ValueError("invalid blocks")
    index = prod((L//gcd(L, 2))**d for L, d in zip(periods, dims, strict=True))
    return index//gcd(index, 4**reflections)


class Price(NamedTuple):
    nodes: int
    frequencies: int
    dimension: int
    lower: int
    upper: int
    shift: int


def price(block: BlockGroup, tables: tuple[Shell, ...], sizes: Vector) -> Price:
    query = block.plan.sphere
    dims = (query.width, len(block.coordinates), *(2*w for w in block.level_widths))
    periods = compact(block, sizes)
    shift = shift_floor(periods, dims, sum(c.odd for c in block.coordinates))
    row = cost(block, sizes)
    if sum(dims) != block.dimension or prod(periods) != row.frequencies:
        raise ArithmeticError("inconsistent filter")
    cap, _ = prime_cap(block, tables, row.nodes)
    mass = block_mass(periods, dims)
    filt = budget(periods, 8+2*log_ceiling(cap), mass, cap)
    box = intervals(block)
    old = schedule(box, filt.eta_bits, log_ceiling(mass))
    grid = grid_plan(len(box), 16*(old.damping_nodes-1), log_ceiling(mass))
    revised = reduce_box(grid, old.radius)
    lo, hi = revised.calls(old.groups, old.damping_nodes)
    visits = row.nodes*row.frequencies
    return Price(row.nodes, row.frequencies, block.dimension+revised.added_dimension,
                 lo*visits, hi*visits, shift)


def rows(center: int, width: int, energy: int, depth: int) -> Iterator[dict[str, int | str]]:
    if depth < 1:
        raise ValueError("positive depth required")
    for curve in models():
        plan = mixed_plan(Trial(curve, center, width, energy, levels=depth))
        blocks = list(cases(plan))
        if not blocks:
            continue
        tables = shell_tables(plan.sphere.params.B, max(max(b.level_widths) for _, b, _ in blocks))
        sizes = lengths(tables)
        for i, block, options in blocks:
            first = price(block, tables, sizes)
            new = [price(b, tables, sizes) for b in options]
            if len({(b.frequencies, b.shift) for b in new}) != 1:
                raise ArithmeticError("parity changed the radial constraints")
            yield dict(p=curve.p, b=curve.b, term=i,
                       part="/".join(str(v) for v in block.parts if v is not None),
                       cap=block.cap, branches=len(new), old_nodes=first.nodes,
                       total_nodes=sum(b.nodes for b in new), old_freq=first.frequencies,
                       freq=new[0].frequencies, old_shift=first.shift, shift=new[0].shift,
                       old_dimension=first.dimension, dimension=max(b.dimension for b in new),
                       old_lower=first.lower, old_upper=first.upper,
                       lower=sum(b.lower for b in new), upper=sum(b.upper for b in new))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sphere", nargs=3, type=int, required=True,
                        metavar=("CENTER", "WIDTH", "ENERGY"))
    parser.add_argument("--levels", type=int, required=True)
    args = parser.parse_args()
    records = rows(*args.sphere, args.levels)
    first = next(records)
    writer = csv.DictWriter(sys.stdout, fieldnames=list(first), lineterminator="\n")
    writer.writeheader()
    writer.writerow(first)
    writer.writerows(records)
