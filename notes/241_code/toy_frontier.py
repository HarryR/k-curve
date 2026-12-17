"""Exact symbolic interpolation and frequency counts for the mixed toy query."""
from __future__ import annotations

import sys
from argparse import ArgumentParser
from dataclasses import dataclass, replace
from itertools import count
from math import prod
from pathlib import Path

if __package__:
    from .sqrt6 import Query, annihilator, mixed_plan, path
    from .frontier import minimum_degree
else:
    if __name__ == "__main__":
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from sqrt6 import Query, annihilator, mixed_plan, path
    from frontier import minimum_degree

from groups import Group, ceil_div, groups, node_count, shifted_pairs
from manuscript import Parameters
from shells import shell_bound
from toy import models


@dataclass(frozen=True)
class Trial(Query):
    levels: int = 1

    @property
    def params(self) -> Parameters:
        normal = super().params
        g = self.levels
        return replace(normal, d=ceil_div(normal.a, 2*g), g=g, Y=normal.B**g)

    def restrict(self, digit: int) -> Trial:
        child = super().restrict(digit)
        return replace(self, center=child.center, width=child.width, energy=child.energy)


@dataclass(frozen=True)
class Counts:
    g: int
    degree: int
    peak: int
    calls: int
    weighted: int
    cutoff: int
    top: int


def periods(group: Group) -> int:
    limits = (group.plan.sphere.energy, group.top_bound, *group.shell_bounds)
    return prod(8*len(limits)*(m+1) for m in limits)


def measure(query: Trial) -> Counts:
    plan = mixed_plan(query)
    branches = 1 << len(plan.basis)
    peak = calls = weighted = top = 0
    for term in plan.terms:
        for group in groups(plan, term):
            N = node_count(group, sum(1 for _ in shifted_pairs(group)))
            signs = 1 << sum(part is not None and part >= 0 for part in group.parts)
            peak = max(peak, N)
            calls += branches*N
            weighted += branches*N*signs*periods(group)
            top = max(top, group.top_bound)
    return Counts(query.levels, minimum_degree(query.curve.p, peak), peak, calls,
                  weighted, max(t.bounds.cutoff for t in plan.terms), top)


def sweep(query: Trial) -> list[Counts]:
    """Stop once the next and all subsequent g lose on each of the three counts."""
    cm = annihilator(query.curve)
    B = query.params.B
    records = []
    for g in count(1):
        Y = B**g
        if records and Y > max(abs(cm.a), abs(cm.b)):
            # Beyond this point all steps are at place zero and never change.
            if not any(s.depth for s in path(cm, Y)):
                raise ValueError("expected a nontrivial quotient on these models")
            m = shell_bound(B, 1)+1
            floor = 1+12*Y**2*m
            frequency_floor = (8*(g+2))**(g+2)*m**g
            if (floor >= min(r.calls for r in records) and
                    floor*frequency_floor >= min(r.weighted for r in records)):
                return records
        records.append(measure(replace(query, levels=g)))
    raise ArithmeticError("unreachable")


def report(center: int, width: int, energy: int) -> None:
    print("p,b,g,degree,peak,calls,weighted,K,top")
    for c in models():
        for r in sweep(Trial(c, center, width, energy)):
            print(c.p, c.b, r.g, r.degree, r.peak, r.calls, r.weighted,
                  r.cutoff, r.top, sep=",", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sphere", nargs=3, type=int, required=True,
                        metavar=("CENTER", "WIDTH", "ENERGY"))
    report(*parser.parse_args().sphere)
