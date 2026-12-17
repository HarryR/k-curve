"""Split long angles, pool the resulting digit levels, and charge the new intervals."""
from __future__ import annotations

import sys
from argparse import ArgumentParser
from dataclasses import dataclass
from math import isqrt, prod
from pathlib import Path
from typing import NamedTuple

if __package__:
    from .frequencies import Trial, counts, lengths, mixed_plan, models, shell_tables
else:
    if __name__ == "__main__":
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from frequencies import Trial, counts, lengths, mixed_plan, models, shell_tables

from bounds import triangular
from groups import Coordinate, Forms, Group, ceil_div, groups, node_count, shifted_pairs
from lifting import Lift, split_denominator
from manuscript import ceil_root
from nets import Vector
from shells import shell_bound


class Evaluation(NamedTuple):
    forms: Forms
    remainders: Vector
    modulus: int

    def canonical(self) -> bool:
        return all(0 <= value < self.modulus for value in self.remainders)


@dataclass(frozen=True)
class BlockGroup(Group):
    original: Group
    cap: int

    @property
    def extra(self) -> int:
        return len(self.coordinates)-len(self.original.coordinates)

    def evaluate(self, z: Vector) -> Evaluation:
        """Return polynomial data and the extra affine tests, without applying the tests."""
        if len(z) != self.dimension:
            raise ValueError("wrong dimension")
        B = self.plan.sphere.params.B
        M = B**self.cap
        rad = isqrt(B-1)
        pos = self.plan.sphere.width
        old = list(z[:pos])
        energies = [0]*self.cap
        remainders = []
        top = 0
        for c in self.original.coordinates:
            m = min(self.cap, c.levels)
            low = z[pos:pos+2*m]
            tail = z[pos+2*m]
            pos += 2*m+1
            top += tail**2
            old.extend(low)
            if c.levels <= self.cap:
                old.append(tail)
                continue
            remainder = M*tail+sum(B**j*(low[2*j]+rad*low[2*j+1]) for j in range(m))
            remainders.append(remainder)
            n = c.levels-m
            high = z[pos:pos+2*n]
            top += z[pos+2*n]**2
            # Embed the low top digit in the next v slot for the old polynomial forms.
            old.extend((high[0]+tail, *high[1:], z[pos+2*n]))
            pos += 2*n+1
            for j in range(n):
                energies[j] += high[2*j]**2+high[2*j+1]**2
        base = self.original.forms(tuple(old))
        # The old low energies already include any parity substitution for L.
        shells = tuple(a+b for a, b in zip(base.shells[:self.cap], energies, strict=True))
        return Evaluation(base._replace(shells=shells, top=top), tuple(remainders), M)

    def forms(self, z: Vector) -> Forms:
        """Finite differences only. Use evaluate() for the full interval list."""
        return self.evaluate(z).forms


def split(group: Group, cap: int) -> BlockGroup:
    """Pool the new coordinates *before* computing the bounds of Sections 6 and 7."""
    g = group.plan.sphere.params.g
    if not g <= cap <= len(group.shell_bounds):
        raise ValueError("cap outside active range")
    B = group.plan.sphere.params.B
    M = B**cap
    coords = []
    for c in group.coordinates:
        if c.levels <= cap:
            coords.append(c)
        else:
            if c.odd:
                raise ValueError("the reflected odd angle must stay intact")
            coords.extend((Coordinate(cap, M-1),
                           Coordinate(c.levels-cap, ceil_div(c.required, M))))
    H = tuple(shell_bound(B, sum(c.levels > j for c in coords)) for j in range(cap))
    rad = isqrt(B-1)
    spill = ceil_div((1+rad)*ceil_root(2*max(H)), B-1)
    top = sum((ceil_div(c.required, B**c.levels)+spill)**2 for c in coords)
    low, high = ceil_root(max(H)), ceil_root(top)
    C = max(1, ceil_root(group.plan.sphere.energy), low, high)
    limits = []

    def bound(m: int) -> int:
        return (1+rad)*low*((B**m-1)//(B-1))+B**m*high

    for c in group.coordinates:
        if c.odd:
            C = max(C, ceil_div(c.levels*low+1+high, 2))
        limits.append(bound(c.levels) if c.levels <= cap
                      else bound(cap)+M*bound(c.levels-cap))
    values = iter(limits)
    exponent = 0
    for part in group.parts:
        ell = next(values)
        if part == -1:
            ell = (ell+1)//2
            next(values)
        elif part is not None:
            nu, k = next(values), next(values)
            exponent += triangular(nu+1)+nu*k
        exponent += triangular(ell+1)
    return BlockGroup(group.plan, group.term, group.parts, tuple(coords), H, top, C,
                      exponent, group, cap)


def lift_blocks(block: BlockGroup) -> Lift:
    """The pooled width can exceed the original three coordinates per quotient."""
    sphere = block.plan.sphere
    tables = shell_tables(sphere.params.B, max(block.level_widths))
    levels = tuple(tables[w-1] for w in block.level_widths)
    denominator = prod(t.denominator for t in levels)
    p = sphere.curve.p
    modulus = p*split_denominator(p, denominator)[0]
    entries = tuple(tuple(x % modulus for x in t.numerators) for t in levels)
    return Lift(p, levels, denominator, modulus, entries)


class Cost(NamedTuple):
    cap: int
    nodes: int
    frequencies: int
    intervals: int

    def squared(self, n: int) -> int:
        """Square of the leading proxy N * F * n^(intervals/2), no rounding."""
        return (self.nodes*self.frequencies)**2*n**self.intervals


def cost(block: BlockGroup, sizes: Vector) -> Cost:
    nodes = node_count(block, sum(1 for _ in shifted_pairs(block)))
    F = counts(block, sizes).trimmed
    return Cost(block.cap, nodes, F, block.extra+sum(p is not None for p in block.parts))


def leading_choice(group: Group) -> tuple[int, bool]:
    """Cheapest cap and whether B^(2c) n^(a/2) fits the Y³ n^(d/2) target."""
    params = group.plan.sphere.params
    h = sum(p is not None for p in group.parts)
    depths = [c.levels for c in group.coordinates if c.levels > params.g]

    def squared(cap: int) -> int:
        extra = sum(m > cap for m in depths)
        return params.B**(4*cap)*params.n**(h+extra)

    best = min([params.g, *depths], key=squared)
    return best, squared(best) <= params.Y**6*params.n**params.d


def report(center: int, width: int, energy: int, levels: int) -> None:
    print("p,b,term,part,cap,nodes,frequencies,intervals,proxy_squared")
    for c in models():
        plan = mixed_plan(Trial(c, center, width, energy, levels=levels))
        params = plan.sphere.params
        cases = [(i, group) for i, t in enumerate(plan.terms) for group in groups(plan, t)
                 if len(group.shell_bounds) > levels]
        blocks = [(i, split(group, cap)) for i, group in cases
                  for cap in range(levels, len(group.shell_bounds)+1)]
        if not blocks:
            continue
        sizes = lengths(shell_tables(params.B, max(max(b.level_widths) for _, b in blocks)))
        for i, block in blocks:
            row = cost(block, sizes)
            parts = "/".join(str(v) for v in block.parts if v is not None)
            print(c.p, c.b, i, parts, *row, row.squared(params.n), sep=",", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--sphere", nargs=3, type=int, required=True,
                        metavar=("CENTER", "WIDTH", "ENERGY"))
    parser.add_argument("--levels", type=int, required=True)
    args = parser.parse_args()
    report(*args.sphere, args.levels)
