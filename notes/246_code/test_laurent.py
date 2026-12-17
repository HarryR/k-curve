"""Small formal coefficient checks and symbolic counts on certified CM inputs."""
from __future__ import annotations

import csv
import unittest
from collections import Counter
from itertools import product
from pathlib import Path

from laurent import leading, quotient_rows, shifted_count, support, theta_count, triangular
from factored import Series, power_sum, quotient
from measure import Trial, degree_zero, mixed_plan, models, rows, simplify, vector
from annihilator import FourNet, Step, annihilator
from manuscript import columns, transform
from sqrt6 import endpoints, raw_factors


class LaurentTests(unittest.TestCase):
    def test_factored_specialization(self) -> None:
        for modulus in (2, 3, 9, 17):
            for b in (1, 3, 5, 17):
                rows = list(quotient_rows(b, 12))
                for digits in ((1,), (1, 1, -1), (-1, 0, 2)):
                    z = Series(modulus, digits+(0,)*(len(rows)-len(digits)))
                    inverse = z.inverse()
                    expected = z.constant(0)
                    powers: dict[int, Series] = {}
                    for k, row in enumerate(rows):
                        for w, c in row.items():
                            if w not in powers:
                                powers[w] = power_sum(z if w >= 0 else inverse, abs(w))[0]
                            expected = expected+powers[w].scale_shift(c, k)
                    self.assertEqual(quotient(z, b), expected)
                    if digits == (1,):
                        self.assertEqual(expected, z.constant(b))

    def test_direct_division(self) -> None:
        for b in range(1, 18, 2):
            seen: dict[int, int] = {}
            for n, row in enumerate(quotient_rows(b, 128)):
                self.assertEqual(sum(row.values()), b if n == 0 else 0)
                for w, c in row.items():
                    self.assertEqual(row[b-1-w], c)
                    if w not in seen:
                        self.assertEqual(leading(b, w), (n, c))
                        seen[w] = c
                self.assertEqual(support(b, n), (min(seen), max(seen), len(seen)))
                if b > 1:
                    # Extra empirical property, not assumed by the support theorem.
                    self.assertEqual(row.keys(), seen.keys())
                    self.assertTrue(all(c*seen[w] > 0 for w, c in row.items()))
                if n <= 12:
                    for copies in (1, 2, 5):
                        translated = {w+i*b for w in seen for i in range(copies)}
                        self.assertEqual(shifted_count(b, n, copies), len(translated))

    def test_period_boundaries(self) -> None:
        for b in (3, 5, 17, 257, 2**32+1):
            D = b*b-1
            for h in (-10, -1, 0, 1, 2, 10**6):
                for offset in (-2, -1, 0, b-1, b, b+1, D//2):
                    w = h*D+offset
                    v = leading(b, w)
                    self.assertEqual(v, leading(b, b-1-w))
                    self.assertEqual(v is None, (w+1) % (b+1) == 0)
                    if v:
                        self.assertEqual(leading(b, w+D),
                                         (v.degree+w+triangular(b), v.coefficient))
                        self.assertGreaterEqual(support(b, v.degree).high, w)
                        if w >= b and v.degree:
                            self.assertLess(support(b, v.degree-1).high, w)

    def test_theta_square(self) -> None:
        for K in (0, 1, 7, 64):
            half = theta_count(K)//2
            indices = range(1-half, half+1)
            self.assertTrue(all(triangular(i) <= K for i in indices))
            self.assertGreater(triangular(half+1), K)
            powers = {i+j for i, j in product(indices, repeat=2)
                      if triangular(i)+triangular(j) <= K}
            self.assertEqual(len(powers), theta_count(K, squared=True))

    def test_formal_slopes(self) -> None:
        # Compare exact symbolic keys at small degree, including shared intercepts.
        from measure import box
        for c in models():
            plan = mixed_plan(Trial(c, 0, 2, 5, levels=3))
            for term in plan.terms:
                _, slim, squares = simplify(plan, term)
                for K in (0, 2):
                    choices = []
                    for i, f in enumerate(slim.factors):
                        if f.multiplier is None:
                            half = theta_count(K)//2
                            indices = range(1-half, half+1)
                            choices.append({a+b for a in indices for b in indices
                                            if triangular(a)+triangular(b) <= K}
                                           if i in squares else set(indices))
                        else:
                            choices.append(set().union(*quotient_rows(f.multiplier, K)))
                    expected = box(slim.factors, squares, K)
                    for slopes in (False, True):
                        basis = [vector(f, slopes) for f in slim.factors]
                        keys = {tuple(sum(x*y for x, y in zip(weights, row, strict=True))
                                      for row in zip(*basis, strict=True))
                                for weights in product(*choices)}
                        self.assertEqual(len(keys), expected[int(slopes)])

    def test_multiple_places(self) -> None:
        # Synthetic steps on a real column basis. No assumption that these steps
        # form an annihilator. The grade and rank arguments apply to any such link.
        c = next(models())
        points = FourNet(c, c.target, annihilator(c)).points
        sphere = Trial(c, -3, 2, 5, levels=1)
        Y = sphere.params.Y
        for axis, place, digit in product((0, 1), (1, 2, 4), (1, 2, Y-2, Y-1)):
            odds = (digit,) if digit % 2 else (digit-1, 1)
            steps = (Step(1-axis, 1, 1, 0), *(Step(axis, -1, u, place) for u in odds))
            raw = raw_factors(endpoints(steps, Y), 1, steps[1], Y)
            basis = columns(sphere, {key for f in raw for key in f.expand(sphere)}, points)
            factors = tuple(transform(f, sphere, basis) for f in raw)
            amount = degree_zero(sphere, tuple(col.shift for col in basis), factors)
            self.assertEqual(amount, odds[0]*Y**place)
            self.assertGreaterEqual(3*amount, (digit+1)*Y**place)

    def test_saved_data(self) -> None:
        with Path(__file__).with_name("modes.csv").open(newline="") as file:
            data = list(csv.DictReader(file))
        self.assertEqual(data, [{k: str(v) for k, v in r.items()} for r in rows(0, 2, 5, 3)])
        self.assertEqual(Counter((r["affine_rank"], r["slope_rank"]) for r in data),
                         {("3", "2"): 9, ("2", "2"): 9, ("1", "1"): 2})


if __name__ == "__main__":
    unittest.main()
