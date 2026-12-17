"""Compare Section 8.2 periods on the mixed groups of note 241, without visiting nodes."""
from __future__ import annotations

import sys
from argparse import ArgumentParser
from dataclasses import dataclass
from math import prod
from pathlib import Path
from typing import NamedTuple

if __package__:
    from .damping import Filter, auxiliary
else:
    if __name__ == "__main__":
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from damping import Filter, auxiliary

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "241_code"))
from toy_frontier import Trial, annihilator, mixed_plan, models, periods
from groups import Group, groups, node_count, shifted_pairs
from manuscript import Transformed
from shells import Shell, shell_tables


class Products(NamedTuple):
    manuscript: int
    unpadded: int
    trimmed: int


def lengths(tables: tuple[Shell, ...]) -> tuple[int, ...]:
    """Last nonzero pivot weight plus one, indexed by width starting at 1."""
    return tuple(max(j for j, a in enumerate(t.numerators) if a) + 1 for t in tables)


def compact(group: Group, sizes: tuple[int, ...]) -> tuple[int, ...]:
    return (group.plan.sphere.energy+1, group.top_bound+1,
            *(sizes[w-1] for w in group.level_widths))


def filter_plan(group: Group, sizes: tuple[int, ...], prime: int) -> Filter:
    dimensions = (group.plan.sphere.width, len(group.coordinates),
                  *(2*w for w in group.level_widths))
    return auxiliary(compact(group, sizes), dimensions, prime)


def counts(group: Group, sizes: tuple[int, ...]) -> Products:
    short = compact(group, sizes)
    return Products(periods(group), short[0]*short[1]*prod(H+1 for H in group.shell_bounds),
                    prod(short))


@dataclass(frozen=True)
class Record:
    peak: int
    calls: int
    weighted: Products


def measure(plan: Transformed, sizes: tuple[int, ...]) -> Record:
    branches = 1 << len(plan.basis)
    peak = calls = 0
    totals = [0]*len(Products._fields)
    for term in plan.terms:
        for group in groups(plan, term):
            N = node_count(group, sum(1 for _ in shifted_pairs(group)))
            peak = max(peak, N)
            calls += branches*N
            signs = 1 << sum(p is not None and p >= 0 for p in group.parts)
            for i, value in enumerate(counts(group, sizes)):
                totals[i] += branches*N*signs*value
    return Record(peak, calls, Products(*totals))


def lower_bound(plan: Transformed, sizes: tuple[int, ...]) -> int:
    """One reflected group, valid from this g onward once every step is at place zero."""
    query = plan.sphere
    cm = annihilator(query.curve)
    Y = query.params.Y
    if Y <= max(abs(cm.a), abs(cm.b)):
        return 0
    for term in plan.terms:
        if any(f.multiplier is not None for f in term.factors):
            group = next(groups(plan, term))
            # Every reflected angle has at least g levels. One has 2g.
            width = len(group.coordinates)
            g = query.params.g
            shell_product = (sizes[width-1]*sizes[0])**g
            # K >= 4Y², hence the required top readings for L,w are >= 10,16.
            top = 10**2+16**2
            scale = max(max(group.shell_bounds), top)+1
            nodes = 1+12*Y**2*scale
            return ((1 << len(plan.basis))*nodes*(query.energy+1)*(top+1)*shell_product)
    raise ValueError("need a quotient for the reflected-group stopping bound")


def sweep(center: int, width: int, energy: int, levels: int) -> None:
    if levels < 1:
        raise ValueError("expected at least one level")
    print("p,b,g,peak,calls", *Products._fields, "next_floor", sep=",")
    for c in models():
        plans = [mixed_plan(Trial(c, center, width, energy, levels=g))
                 for g in range(1, levels+2)]
        B = plans[0].sphere.params.B
        largest = max(max(group.level_widths) for plan in plans
                      for term in plan.terms for group in groups(plan, term))
        sizes = lengths(shell_tables(B, largest))
        for plan, following in zip(plans, plans[1:]):
            r = measure(plan, sizes)
            print(c.p, c.b, plan.sphere.params.g, r.peak, r.calls, *r.weighted,
                  lower_bound(following, sizes), sep=",", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sphere", nargs=3, type=int, required=True,
                        metavar=("CENTER", "WIDTH", "ENERGY"))
    parser.add_argument("--levels", type=int, required=True)
    args = parser.parse_args()
    sweep(*args.sphere, args.levels)
