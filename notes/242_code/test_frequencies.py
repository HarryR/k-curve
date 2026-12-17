"""Exact algebra checks and comparison against the original 60 planner rows."""
from __future__ import annotations

import csv
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt, prod
from pathlib import Path
from unittest import TestCase

if __package__:
    from .damping import Filter, budget, ceil_log2
    from .support import full_box
    from .frequencies import (Trial, counts, filter_plan, groups, lengths, lower_bound,
                              measure, mixed_plan, models, shell_tables)
else:
    from damping import Filter, budget, ceil_log2
    from support import full_box
    from frequencies import (Trial, counts, filter_plan, groups, lengths, lower_bound,
                             measure, mixed_plan, models, shell_tables)

from lifting import lift_group
from manuscript import Sphere, prepare
from test_sqrt6 import ShortRadix


def invert(f: Filter, axis: int, table: tuple[int, ...], energy: int) -> dict[Fraction, Fraction]:
    """Keep exp(pi * growth) formal. Sum roots of unity by complete cosets."""
    L = f.periods[axis]
    phases: dict[Fraction, Counter[Fraction]] = defaultdict(Counter)
    for b in range(L):
        for weight, growth, turns in f.coefficient(axis, table, b):
            gap = growth-Fraction(f.damping*energy, L)
            phases[gap][(turns+Fraction(b*energy, L)) % 1] += weight
    out = {}
    for gap, row in phases.items():
        if set(row) == {0}:
            out[gap] = row[Fraction(0)]
        elif len(set(row.values())) != 1 or set(row) != {Fraction(i, len(row)) for i in range(len(row))}:
            raise ArithmeticError("unmatched phases")
    return out


def read(path: Path) -> list[dict[str, int]]:
    with path.open(newline="") as source:
        return [{k: int(v) for k, v in row.items()} for row in csv.DictReader(source)]


class Periods(TestCase):
    def test_signed_inversion(self) -> None:
        tables = ((-3,), (1, 0, -3, 1), (0, 0, 0, 0, 0, 1))
        f = budget(tuple(map(len, tables)), 20, 1000, 3)
        for i, table in enumerate(tables):
            for energy in range(3*len(table)+1):
                copies, j = divmod(energy, len(table))
                expected = {-copies*f.damping: table[j]} if table[j] else {}
                self.assertEqual(invert(f, i, table, energy), expected)

    def test_alias_certificate(self) -> None:
        for h in (1, 2, 7, 80):
            for mass, amplitude in ((1, 1), (129, 7), (1 << 23, 1 << 16)):
                for p0 in (0, 1, 64):
                    f = budget((3,)*h, p0, mass, amplitude)
                    self.assertGreaterEqual(f.alias_bits, p0+5)
                    if amplitude >= 2:
                        self.assertEqual(f.damping, p0+ceil_log2(mass)+h*ceil_log2(amplitude)+12)
                    self.assertGreater(f.theta_bits, f.eta_bits)
                    self.assertGreater(f.eta_bits, p0)
        with self.assertRaises(ValueError):
            budget((0,), 0, 1, 1)

    def test_hankel(self) -> None:
        # Tiny independent energy axes only. A hole need not reduce rank.
        tables = ((1, 0, -3), (0, 1))
        indices = list(product(*(range(len(t)) for t in tables)))
        last = prod(t[-1] for t in tables)
        for i, x in enumerate(indices):
            for j, y in enumerate(reversed(indices)):
                value = prod(t[u+v] if u+v < len(t) else 0
                             for t, u, v in zip(tables, x, y, strict=True))
                if i >= j:
                    self.assertEqual(value, last if i == j else 0)

    def test_middle_support(self) -> None:
        probes = (1, 2)
        families = Counter()
        for c in models():
            for plan in (prepare(Sphere(c, 0, 2, 5)), mixed_plan(ShortRadix(c, 0, 2, 5))):
                for term in plan.terms:
                    for group in groups(plan, term):
                        if group.parts.count(0) < 2 or set(group.parts) - {None, 0}:
                            continue
                        witness = full_box(group)
                        self.assertIsNotNone(witness)
                        if witness is None:
                            continue
                        families[type(plan.sphere)] += 1
                        # A boundary probe using the first two long k coordinates.
                        z = list(probes)
                        q = 0
                        for coord in group.coordinates:
                            if coord.levels == 0:  # nu
                                z.append(-1)
                            elif coord.levels == 2*plan.sphere.params.g:  # k
                                for H in group.shell_bounds:
                                    z.extend((-isqrt(2*H-3) if q == 0 else -1, -1))
                                z.append(-witness.top_digit)
                                q += 1
                            else:
                                z.extend([0]*(2*coord.levels+1))
                        forms = group.forms(tuple(z))
                        self.assertEqual(q, 2)
                        self.assertEqual(forms.shells, tuple(isqrt(2*H-3)**2+3
                                                           for H in group.shell_bounds))
                        self.assertLessEqual(forms.top, group.top_bound)
                        self.assertLessEqual(forms.exponent, witness.max_exponent)
                        self.assertLessEqual(witness.max_exponent, term.bounds.cutoff)
                        for left, right in forms.tests:
                            self.assertLess(left, 0)
                            self.assertGreaterEqual(right, 0)
        self.assertEqual(families, {Sphere: 10, ShortRadix: 7})

    def test_real_tables(self) -> None:
        curve = next(models())
        plan = mixed_plan(Trial(curve, 0, 2, 5, levels=3))
        group = next(groups(plan, plan.terms[0]))
        lift = lift_group(group)
        sizes = lengths(shell_tables(plan.sphere.params.B, max(group.level_widths)))
        # A small prime exercises reduction only. No auxiliary CRT reconstruction.
        prime = curve.p
        f = filter_plan(group, sizes, prime)
        self.assertEqual(f.count, counts(group, sizes).trimmed)
        for axis, (level, L) in enumerate(zip(lift.levels, f.periods[2:], strict=True), 2):
            self.assertFalse(any(level.numerators[L:]))
            short = lift.auxiliary_table(axis-2, prime)[:L]
            for J in (L-1, L, 2*L-1):
                copies, j = divmod(J, L)
                self.assertEqual(invert(f, axis, short, J),
                                 {-copies*f.damping: short[j]} if short[j] else {})

    def test_saved_counts(self) -> None:
        directory = Path(__file__).resolve().parent
        new = read(directory/"frequencies.csv")
        old = read(directory.parent/"241_code"/"toy_frontier.csv")
        by_curve: dict[tuple[int, int], list[dict[str, int]]] = defaultdict(list)
        for a, b in zip(new, old, strict=True):
            for key in ("p", "b", "g", "calls", "peak"):
                self.assertEqual(a[key], b[key])
            self.assertEqual(a["manuscript"], b["weighted"])
            self.assertGreater(a["manuscript"], a["unpadded"])
            self.assertGreater(a["unpadded"], a["trimmed"])
            by_curve[a["p"], a["b"]].append(a)
        self.assertEqual(set(by_curve), {(c.p, c.b) for c in models()})
        for rows in by_curve.values():
            self.assertEqual([r["g"] for r in rows], list(range(1, len(rows)+1)))
            for prev, curr in zip(rows, rows[1:]):
                self.assertLessEqual(prev["next_floor"], curr["trimmed"])
            h = 2*(len(rows)+1)+2
            for key, best in (("manuscript", 1), ("unpadded", 3), ("trimmed", 3)):
                self.assertEqual(min(rows, key=lambda r: r[key])["g"], best)
                factor = (8*h)**h if key == "manuscript" else 1
                self.assertGreater(factor*rows[-1]["next_floor"], rows[best-1][key])

    def test_recompute(self) -> None:
        row = read(Path(__file__).with_name("frequencies.csv"))[0]
        c = next(models())
        plan = mixed_plan(Trial(c, 0, 2, 5, levels=row["g"]))
        width = max(max(g.level_widths) for term in plan.terms for g in groups(plan, term))
        sizes = lengths(shell_tables(plan.sphere.params.B, width))
        result = measure(plan, sizes)
        self.assertEqual(result.weighted._asdict(), {k: row[k] for k in result.weighted._fields})
        following = mixed_plan(Trial(c, 0, 2, 5, levels=row["g"]+1))
        self.assertEqual(lower_bound(following, sizes), row["next_floor"])
