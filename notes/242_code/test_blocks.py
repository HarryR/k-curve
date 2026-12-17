"""Regression checks for splitting long signed angles, with no search over scalar words."""
from __future__ import annotations

import csv
from collections import Counter, defaultdict
from math import isqrt
from pathlib import Path
from unittest import TestCase

if __package__:
    from .blocks import (Trial, cost, groups, leading_choice, lengths, lift_blocks, mixed_plan, models,
                         shell_tables, split)
else:
    from blocks import (Trial, cost, groups, leading_choice, lengths, lift_blocks, mixed_plan, models,
                        shell_tables, split)

from groups import Coordinate, Group
from manuscript import Sphere, prepare
from nets import Vector
from test_sqrt6 import ShortRadix


def encode(c: Coordinate, y: int, B: int) -> Vector:
    """One explicit lift for probe data, using a balanced Gaussian representative."""
    digits = []
    rad = isqrt(B-1)
    for _ in range(c.levels):
        a = (y+B//2) % B-B//2
        w = (a+rad//2)//rad
        digits.extend((a-rad*w, w))
        y = (y-a)//B
    if c.odd:
        digits[0] = (digits[0]-1+sum(digits[2::2])+y)//2
    return (*digits, y)


def probe(group: Group, y: int, cap: int, shift: int = 0) -> Vector:
    B = group.plan.sphere.params.B
    M = B**cap
    z = [1, 2]
    for c in group.coordinates:
        if c.levels <= cap:
            value = y if c.levels > group.plan.sphere.params.g else (-3 if c.odd else -1)
            z.extend(encode(c, value, B))
        else:
            hi, lo = divmod(y, M)
            z.extend(encode(Coordinate(cap, 0), lo+shift*M, B))
            z.extend(encode(Coordinate(c.levels-cap, 0), hi-shift, B))
    return tuple(z)


class Blocks(TestCase):
    def verify(self, group: Group, cap: int) -> None:
        block = split(group, cap)
        self.assertEqual(sum(group.level_widths), sum(block.level_widths))
        self.assertEqual(block.dimension, group.dimension+block.extra)
        B = group.plan.sphere.params.B
        M = B**cap
        for y in (-M-1, -M, -1, 0, M-1, M):
            ref = group.forms(probe(group, y, len(group.shell_bounds)))
            for shift in (-1, 0, 1):
                z = probe(group, y, cap, shift)
                data = block.evaluate(z)
                f = data.forms
                self.assertEqual(f[:4], ref[:4])
                self.assertEqual(f.tests, ref.tests)
                self.assertEqual(data.remainders, (y % M+shift*M,)*block.extra)
                self.assertEqual(data.canonical(), not shift or not block.extra)
                self.assertLessEqual(max(map(abs, z)), block.C)
                self.assertLessEqual(f.top, block.top_bound)
                self.assertLessEqual(abs(f.exponent), block.exponent_bound)
                self.assertTrue(all(j <= H for j, H in zip(f.shells, block.shell_bounds,
                                                          strict=True)))
                if not block.extra:
                    self.assertEqual(f, ref)
                    self.assertEqual(block.exponent_bound, group.exponent_bound)
                    self.assertEqual(block.C, group.C)

    def test_several_depths(self) -> None:
        c = next(models())
        plan = mixed_plan(Trial(c, 0, 2, 5, levels=3))
        for term in plan.terms:
            for group in groups(plan, term):
                params = plan.sphere.params
                prices = {}
                for cap in range(plan.sphere.params.g, len(group.shell_bounds)+1):
                    self.verify(group, cap)
                    b = split(group, cap)
                    windows = sum(p is not None for p in b.parts)+b.extra
                    prices[cap] = params.B**(4*cap)*params.n**windows
                best = min(prices, key=prices.__getitem__)
                self.assertEqual(leading_choice(group),
                                 (best, prices[best] <= params.Y**6*params.n**params.d))

    def test_multiple_long_coordinates(self) -> None:
        examples = Counter()
        for c in models():
            for plan in (prepare(Sphere(c, 0, 2, 5)), mixed_plan(ShortRadix(c, 0, 2, 5))):
                for t in plan.terms:
                    for group in groups(plan, t):
                        if group.parts.count(-1)+group.parts.count(0) > 1:
                            self.verify(group, plan.sphere.params.g)
                            examples[type(plan.sphere)] += 1
        self.assertEqual(examples, {Sphere: 40, ShortRadix: 28})

    def test_pooled_lift(self) -> None:
        plan = mixed_plan(Trial(next(models()), 0, 2, 5, levels=3))
        group = next(g for g in groups(plan, plan.terms[0]) if 1 in g.parts)
        block = split(group, plan.sphere.params.g)
        self.assertGreater(max(block.level_widths), max(group.level_widths))
        lift = lift_blocks(block)
        self.assertEqual(tuple(t.cutoff for t in lift.levels), block.shell_bounds)
        self.assertEqual(lift.divide_low([lift.denominator]), [1])

    def test_sweep(self) -> None:
        by_group = defaultdict(list)
        with Path(__file__).with_name("blocks.csv").open(newline="") as source:
            for row in csv.DictReader(source):
                key = tuple(int(row[k]) for k in ("p", "b", "term", "part"))
                by_group[key].append({k: int(v) for k, v in row.items()})
        self.assertEqual(len(by_group), 68)
        wins = 0
        for rows in by_group.values():
            self.assertLess(rows[0]["frequencies"], rows[-1]["frequencies"])
            self.assertEqual(rows[0]["intervals"], rows[-1]["intervals"]+1)
            wins += rows[0]["proxy_squared"] < rows[-1]["proxy_squared"]
        self.assertEqual(wins, 64)
        c = next(models())
        rows = by_group[c.p, c.b, 0, -1]
        plan = mixed_plan(Trial(c, 0, 2, 5, levels=rows[0]["cap"]))
        group = next(groups(plan, plan.terms[0]))
        for row in (rows[0], rows[-1]):
            block = split(group, row["cap"])
            sizes = lengths(shell_tables(plan.sphere.params.B, max(block.level_widths)))
            result = cost(block, sizes)
            self.assertEqual(result.squared(plan.sphere.params.n), row["proxy_squared"])
