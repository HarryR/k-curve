"""Reprice the caps in note 242 through a specified Section 9 schedule."""
from __future__ import annotations

import csv
import sys
from argparse import ArgumentParser
from math import comb, isqrt, prod
from pathlib import Path
from typing import Iterator

if __package__:
    from .windows import log_ceiling, scales, schedule
else:
    if __name__ == "__main__":
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from windows import log_ceiling, scales, schedule

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "242_code"))
from blocks import BlockGroup, Trial, cost, groups, lengths, mixed_plan, models, split
from damping import block_mass, budget
from frequencies import compact
from lifting import split_denominator
from manuscript import ceil_root
from shells import Shell, shell_tables


def extension(p: int, nodes: int) -> int:
    degree, size = 1, p
    while size <= nodes:
        degree += 1
        size *= p
    return degree


def intervals(block: BlockGroup) -> tuple[int, ...]:
    """Bound the old nonnegative tests on the enlarged support. Share across signs."""
    params = block.plan.sphere.params
    B = params.B
    M = B**block.cap
    low = (1+isqrt(B-1))*ceil_root(max(block.shell_bounds))
    top = ceil_root(block.top_bound)

    def bound(m: int) -> int:
        if m > block.cap:
            return bound(block.cap)+M*bound(m-block.cap)
        return low*((B**m-1)//(B-1))+top*B**m

    out = []
    for part, factor in zip(block.parts, block.term.factors, strict=True):
        if part is None:
            continue
        if part == -1:
            if factor.multiplier is None:
                raise ValueError("reflected slice without multiplier")
            limit = bound(2*params.g)+factor.multiplier*((bound(params.g)+1)//2)
        else:
            k = bound(2*params.g-part)
            limit = 8*block.term.bounds.cutoff*bound(part)+B**(2*min(part+1, params.g))*(2*k+1)
        out.append(1+limit)
    return (*out, *((M,)*block.extra))


def prime_cap(block: BlockGroup, tables: tuple[Shell, ...], nodes: int) -> tuple[int, int]:
    """Return the Section 8.1 prime ceiling and the assumed extension degree."""
    p = block.plan.sphere.curve.p
    m = extension(p, nodes)
    den = prod(tables[w-1].denominator for w in block.level_widths)
    mod = p*split_denominator(p, den)[0]
    s = block.dimension
    h = 2+block.cap
    J0 = block.C**2+1
    pairs, rem = divmod(nodes-1-block.exponent_bound, 3*block.term.bounds.cutoff*J0)
    if rem:
        raise ValueError("inconsistent interpolation budget")
    pairs += comb(s+2, 2)  # allow every monomial of the separate t exponent
    W = 3*J0*pairs
    threshold = (m-1)*(W+2*pairs)+2
    skips = 2*pairs*mod.bit_length()
    # Bound bit length without constructing (m*mod)^W.
    bits = 2+s*log_ceiling(2*block.C+1)+h*log_ceiling(mod)+W*log_ceiling(m*mod)
    return 16*(threshold+skips+bits+4)**2, m


def rows(center: int, width: int, energy: int, depth: int) -> Iterator[dict[str, int | str]]:
    if depth <= 0:
        raise ValueError("positive depth required")
    for curve in models():
        plan = mixed_plan(Trial(curve, center, width, energy, levels=depth))
        params = plan.sphere.params
        cases = [(i, b) for i, term in enumerate(plan.terms) for group in groups(plan, term)
                 if len(group.shell_bounds) > depth
                 for b in (split(group, depth), split(group, len(group.shell_bounds)))]
        if not cases:
            continue
        tables = shell_tables(params.B, max(max(b.level_widths) for _, b in cases))
        sizes = lengths(tables)
        for i, block in cases:
            row = cost(block, sizes)
            cap, degree = prime_cap(block, tables, row.nodes)
            dims = (width, len(block.coordinates), *(2*w for w in block.level_widths))
            periods = compact(block, sizes)
            mass = block_mass(periods, dims)
            filt = budget(periods, 8+2*log_ceiling(cap), mass, cap)
            windows = intervals(block)
            plan9 = schedule(windows, filt.eta_bits, log_ceiling(mass))
            lower, upper = plan9.gaussians()
            rank = block.dimension+plan9.added_dimension
            visits = row.nodes*row.frequencies
            yield dict(p=curve.p, b=curve.b, term=i,
                       part="/".join(str(v) for v in block.parts if v is not None),
                       cap=row.cap, degree=degree, nodes=row.nodes, frequencies=row.frequencies,
                       intervals=row.intervals, proxy_squared=row.squared(params.n),
                       shared_minimum=visits*(8*scales(params.Y, 16))**block.extra,
                       prime_cap=cap, precision=filt.eta_bits, mass_bits=log_ceiling(mass),
                       lengths="/".join(map(str, windows)), scales=plan9.groups,
                       damping_nodes=plan9.damping_nodes, reciprocal_nodes=plan9.reciprocal_nodes,
                       steps=plan9.steps, radius=plan9.radius, dimension=rank,
                       sign_terms=visits*plan9.sign_terms,
                       gaussian_lower=visits*lower, gaussian_upper=visits*upper,
                       diagonal_lower_bits=(visits*lower).bit_length()-1+2*rank)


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
