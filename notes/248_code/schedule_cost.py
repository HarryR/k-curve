"""Compare note 245's paired schedules with the short-pencil degree budget."""
from __future__ import annotations

import csv
import sys
from argparse import ArgumentParser
from math import comb, isqrt, prod
from pathlib import Path
from typing import Iterator, NamedTuple

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
from cutoff import NOTES, Trial, mixed_plan, models, pencil, revised
from folding import Folded, cases
from spectrum import (block_mass, budget, compact, cost, grid_plan, intervals,
                      lengths, log_ceiling, reduce_box, schedule, shell_tables)
from audit import extension
from lifting import split_denominator
from nets import Vector
from shells import Shell


def empty_slope(K: int, B: int, j: int) -> bool:
    """Strict test, including both signs of the last cone and excluding reflection."""
    return j >= 0 and B**(2*j) > 8*K*((1+isqrt(1+8*K))//2)


def prime_bound(b: Folded, tables: tuple[Shell, ...], nodes: int, m: int) -> int:
    """The prime ceiling of note 243, with the extension covering the ordinates."""
    p = b.plan.sphere.curve.p
    den = prod(tables[w-1].denominator for w in b.level_widths)
    mod = p*split_denominator(p, den)[0]
    s, h, J = b.dimension, b.cap+2, b.C**2+1
    pairs, rem = divmod(nodes-1-b.exponent_bound, 3*b.term.bounds.cutoff*J)
    if rem:
        raise ArithmeticError("wrong pair count")
    pairs += comb(s+2, 2)
    W = 3*J*pairs
    bits = 2+s*log_ceiling(2*b.C+1)+h*log_ceiling(mod)+W*log_ceiling(m*mod)
    threshold = (m-1)*(W+2*pairs)+2
    return 16*(threshold+2*pairs*mod.bit_length()+bits+4)**2


class Plan(NamedTuple):
    nodes: int
    degree: int
    lower: int
    upper: int


def price(b: Folded, tables: tuple[Shell, ...], sizes: Vector, ext: int) -> Plan:
    sphere = b.plan.sphere
    row = cost(b, sizes)
    n = extension(sphere.curve.p, row.nodes)
    m = n+(-n % ext)
    cap = prime_bound(b, tables, row.nodes, m)
    dims = (sphere.width, len(b.coordinates), *(2*w for w in b.level_widths))
    periods = compact(b, sizes)
    mass = block_mass(periods, dims)
    filt = budget(periods, 8+2*log_ceiling(cap), mass, cap)
    box = intervals(b)
    old = schedule(box, filt.eta_bits, log_ceiling(mass))
    grid = grid_plan(len(box), 16*(old.damping_nodes-1), log_ceiling(mass))
    lo, hi = reduce_box(grid, old.radius).calls(old.groups, old.damping_nodes)
    return Plan(row.nodes, m, lo*row.nodes*row.frequencies, hi*row.nodes*row.frequencies)


class Comparison(NamedTuple):
    p: int
    curve_b: int
    link: int
    part: str
    cap: int
    K: int
    nodes: int
    degree: int
    lower: int
    upper: int


def rows(center: int, width: int, energy: int, depth: int) -> Iterator[Comparison]:
    for c in models():
        plan = revised(mixed_plan(Trial(c, center, width, energy, levels=depth)))
        ext = pencil(plan).extension
        B = plan.sphere.params.B
        blocks = list(cases(plan))
        if not blocks:
            continue
        tables = shell_tables(B, max(max(b.level_widths) for _, b, _ in blocks))
        sizes = lengths(tables)
        for i, original, options in blocks:
            slopes = tuple(v for v in original.parts if v is not None)
            K = original.term.bounds.cutoff
            head = c.p, c.b, i, "/".join(map(str, slopes)), original.cap, K
            if any(empty_slope(K, B, j) for j in slopes):
                yield Comparison(*head, 0, 0, 0, 0)
                continue
            prices = [price(b, tables, sizes, ext) for b in options]
            yield Comparison(*head, sum(p.nodes for p in prices), max(p.degree for p in prices),
                             sum(p.lower for p in prices), sum(p.upper for p in prices))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sphere", nargs=3, type=int, required=True,
                        metavar=("CENTER", "WIDTH", "ENERGY"))
    parser.add_argument("--levels", type=int, required=True)
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(Comparison._fields)
    writer.writerows(rows(*args.sphere, args.levels))
