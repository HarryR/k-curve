"""Mixed CM columns and symbolic group costs for note 241's ten toy models."""
from __future__ import annotations

import sys
from argparse import ArgumentParser
from dataclasses import dataclass
from itertools import combinations
from math import prod
from pathlib import Path

if __package__:
    from .annihilator import FourNet, Step, annihilator, path
else:
    if __name__ == "__main__":
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from annihilator import FourNet, Step, annihilator, path

from groups import groups, node_count, shifted_pairs
from manuscript import (Key, Link, Parameters, RawFactor, Sphere, Term, Transformed,
                        ceil_root, columns, degree_bound, dot, prepare, transform)
from nets import Vector
from toy import Toy, models, require

Endpoint = tuple[int, int]


def parameters(n: int) -> Parameters:
    """Only the two annihilator coefficients share the Y-digit capacity."""
    if n < 2:
        raise ValueError("expected n >= 2")
    a = ceil_root(n)
    log_n = (n-1).bit_length()
    d = ceil_root((6*n+log_n-1)//log_n)
    g = (a+2*d-1)//(2*d)
    B = (1 << (2*((n+2*a-1)//(2*a))))+1
    return Parameters(n, a, d, g, B, B**g)


class Query(Sphere):
    @property
    def params(self) -> Parameters:
        return parameters(3+(self.curve.p-1).bit_length())

    def restrict(self, digit: int) -> Query:
        result = super().restrict(digit)
        return Query(result.curve, result.center, result.width, result.energy, result.search)


@dataclass(frozen=True)
class Mixed(RawFactor):
    rotated: Vector = ()

    def expand(self, sphere: Sphere) -> dict[Key, Vector]:
        # The only offset is on the original first column, including for a rotated link.
        rows = super().expand(sphere)
        other = RawFactor(self.rotated, 0, self.multiplier).expand(sphere)
        rows.update({(number+2, place): v for (number, place), v in other.items()})
        return rows


@dataclass(frozen=True)
class Oriented(Term):
    step: Step
    unit: int
    center: int
    places: Vector

    def prefactor(self, x: Vector) -> tuple[int, tuple[tuple[int, int], ...]]:
        if self.step.axis == 0:
            return self.step.sign, ()
        i = self.center+dot(x, self.places)
        return self.step.sign, ((self.unit, i*i+i),)


def endpoints(steps: tuple[Step, ...], Y: int) -> tuple[Endpoint, ...]:
    ends = [(0, 0)]
    for step in steps:
        a, b = ends[-1]
        change = step.sign*step.odd*Y**step.place
        ends.append((a+change, b) if step.axis == 0 else (a, b+change))
    return tuple(ends)


def raw_factors(ends: tuple[Endpoint, ...], j: int, step: Step, Y: int) -> tuple[Mixed, ...]:
    a, b = ends[j]
    c, d = ends[j+1]
    out = [Mixed((a, c), 2, rotated=(b, d))]
    for h, (s, t) in enumerate(ends):
        if h not in (j, j+1):
            out.extend([Mixed((s,), 1, rotated=(t,))]*2)
    # Sign and CM unit occur exactly once per link, outside the quotient string.
    for h in range(step.place+1):
        multiplier = Y if h < step.place else step.odd
        if multiplier > 1:
            axis = (Y**h,)
            out.append(Mixed((), 0, multiplier, axis) if step.axis else
                       Mixed(axis, 0, multiplier))
    return tuple(out)


def mixed_plan(query: Query) -> Transformed:
    if not query.search:
        raise ValueError("the prime order is certified, only search spheres are needed")
    c, params = query.curve, query.params
    cm = annihilator(c)
    net = FourNet(c, c.target, cm)
    steps = path(cm, params.Y)
    ends = endpoints(steps, params.Y)
    require(ends[-1] == (cm.a, cm.b) and len(steps) <= 4*params.d, ends)
    raw = [raw_factors(ends, j, step, params.Y) for j, step in enumerate(steps)]
    keys = {key for terms in raw for f in terms for key in f.expand(query)}
    basis = columns(query, keys, net.points)
    vectors = [col.vector for col in basis]
    constants = tuple(net(v) for v in vectors) + tuple(
        net(tuple(a+b for a, b in zip(v, w, strict=True))) for v, w in combinations(vectors, 2))
    require(all(constants), basis)
    places = tuple(params.B**j for j in range(query.width))
    terms = []
    for j, step in enumerate(steps):
        # Link holds the two coordinates on the active axis only.
        link = Link(ends[j][step.axis], ends[j+1][step.axis], step.odd, step.place)
        fs = tuple(transform(f, query, basis) for f in raw[j])
        require(sum(f.multiplier is not None for f in fs) == step.depth <= params.d, step)
        bounds = degree_bound(query, fs, len(basis))
        terms.append(Oriented(link, fs, bounds, step, cm.beta**2 % c.p, query.center, places))
    return Transformed(query, basis, constants, tuple(terms))


@dataclass(frozen=True)
class Budget:
    rank: int
    shifts: int
    depth: int
    cutoff: int
    groups: int
    expanded: int
    max_nodes: int
    total_nodes: int
    max_dimension: int
    max_width: int


def measure(plan: Transformed) -> Budget:
    rank = len(plan.basis)
    max_depth = max_nodes = total = count = expanded = dimension = width = 0
    for term in plan.terms:
        depth = sum(f.multiplier is not None for f in term.factors)
        max_depth = max(max_depth, depth)
        for group in groups(plan, term):
            nodes = node_count(group, sum(1 for _ in shifted_pairs(group)))
            max_nodes = max(max_nodes, nodes)
            total += nodes
            dimension = max(dimension, group.dimension)
            width = max(width, *group.level_widths)
            count += 1
            # The reflected slice has only one test. Each other difference has two.
            expanded += prod(2 if part is not None and part >= 0 else 1 for part in group.parts)
    return Budget(rank, sum(bool(c.shift) for c in plan.basis), max_depth,
                  max(t.bounds.cutoff for t in plan.terms), count, expanded, max_nodes,
                  (1 << rank)*total, dimension, width)


def compare(curves: tuple[Toy, ...], center: int, width: int, energy: int) -> None:
    for label, kind, planner in (("integer", Sphere, prepare), ("CM", Query, mixed_plan)):
        rows = []
        for c in curves:
            sphere = kind(c, center, width, energy)
            budget = measure(planner(sphere))
            rows.append(budget)
            print(label, c.p, c.b, budget)
        print(label, "slope groups", sum(x.groups for x in rows),
              "separated sums per branch across models", sum(x.expanded for x in rows),
              "group-branch pairs", sum(x.groups << x.rank for x in rows),
              "planned node calls", sum(x.total_nodes for x in rows), flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sphere", nargs=3, required=True, type=int,
                        metavar=("CENTER", "WIDTH", "ENERGY"))
    compare(tuple(models()), *parser.parse_args().sphere)
