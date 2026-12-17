"""Small coefficient identities and symbolic checks on the note 244 cohort."""
from __future__ import annotations

import csv
import unittest
from cmath import exp, pi
from collections import Counter
from dataclasses import replace
from itertools import product
from math import isqrt, lcm
from pathlib import Path

from spectrum import NOTES, Trial, cases, mixed_plan, models, rows, shift_floor
from folding import branches, constants, simplify, theta_terms
from blocks import groups, split
from bounds import triangular


class Spectra(unittest.TestCase):
    def test_laurent_coefficients(self) -> None:
        # A local formal-series test. This loop has no point or scalar input.
        for K in (0, 1, 2, 7, 31, 128):
            old: Counter[tuple[int, int]] = Counter()
            new: Counter[tuple[int, int]] = Counter()
            radius = 1+isqrt(2*K)
            for a, b in product(range(-radius, radius+1), repeat=2):
                degree = triangular(a)+triangular(b)
                if degree <= K:
                    old[degree, a+b] += -1 if (a+b) % 2 else 1
            for parity in (0, 1):
                for j, c in constants(K, parity):
                    for k, power in theta_terms(K-j, parity):
                        new[j+k, power] += -c if parity else c
            self.assertEqual(old, new)

    def test_all_factor_forms(self) -> None:
        for curve in models():
            plan = mixed_plan(Trial(curve, 0, 2, 5, levels=3))
            g = plan.sphere.params.g
            size = 2*g+1
            for _, old, options in cases(plan):
                for b in options:
                    z = tuple((i % 5)-2 for i in range(b.dimension))
                    folded = b.evaluate(z)
                    self.assertEqual(folded.remainders, b.full.evaluate(b.expand(z)).remainders)
                    if not b.copies:
                        self.assertEqual(old.dimension-b.dimension, 2*size)
                        self.assertEqual(folded, b.full.evaluate(z))
                        self.assertEqual(plan.constants[0], 1)
                        for factor in old.term.factors[1:3]:
                            self.assertIsNone(factor.multiplier)
                            self.assertEqual(factor.index(z[:plan.sphere.width]),
                                             (1,)+(0,)*(len(plan.basis)-1))
                        continue
                    # Vary the removed difference angle. All powers and affine tests
                    # must agree, and only the known quadratic degree can change.
                    self.assertEqual(len(b.copies), 1)
                    start, parity = b.copies[0]
                    expanded = b.expand(z)
                    self.assertEqual(old.dimension-b.dimension, size)
                    for v in (-3, -1, 0, 2):
                        data = list(expanded)
                        data[start] += v
                        data[start+size] -= v
                        raw = old.evaluate(tuple(data))
                        self.assertEqual(raw.remainders, folded.remainders)
                        self.assertEqual(raw.forms._replace(
                            exponent=raw.forms.exponent-v*(v+parity),
                            shells=folded.forms.shells, top=folded.forms.top), folded.forms)
                        # Whole-block exchange preserves even the old shell weights.
                        left, middle, right = start, start+size, start+2*size
                        data[left:right] = data[middle:right]+data[left:middle]
                        self.assertEqual(old.evaluate(tuple(data)), raw)
                    # Compression counts the retained coordinates exactly once.
                    before = b.full.forms(expanded)
                    for j in range(g):
                        at = start+2*j
                        self.assertEqual(folded.forms.shells[j],
                                         before.shells[j]-expanded[at]**2-expanded[at+1]**2)
                    self.assertEqual(folded.forms.top, before.top-expanded[start+2*g]**2)

    def test_shift_bound(self) -> None:
        # One parity substitution (a,b) -> (2a-b,b) on two radial coordinates.
        for l, m in ((3, 9), (4, 8), (6, 10), (8, 16)):
            image = {((4*(2*a-b)) % l, (-2*(2*a-b)*m+2*b*l) % (l*m))
                     for a, b in product(range(lcm(l, m)), repeat=2)}
            self.assertGreaterEqual(len(image), shift_floor((l, m), (1, 1), 1))

    def test_two_pairs(self) -> None:
        plan = mixed_plan(Trial(next(models()), 0, 2, 5, levels=3))
        term = plan.terms[0]
        # Duplicate the repeated pair again to check the general block offsets.
        fs = term.factors
        extra = replace(term, factors=fs[:3]+fs[1:3]+fs[3:])
        raw, slim, pairs = simplify(plan, extra)
        g = plan.sphere.params.g
        original = split(next(groups(plan, raw)), g)
        reduced = split(next(groups(plan, slim)), g)
        options = list(branches(original, reduced, pairs))
        self.assertEqual(len(options), 4)
        for b in options:
            z = tuple(range(b.dimension))
            expected = list(z)
            for offset, parity in reversed(b.copies):
                duplicate = list(z[offset:offset+2*g+1])
                duplicate[0] += parity
                expected[offset:offset] = duplicate
            self.assertEqual(tuple(expected), b.expand(z))

    def test_sphere_cancellation(self) -> None:
        # One period of the actual scalar filter. The two axes separate at b=0.
        energy, width = 5, 2
        L = energy+1
        char = [exp(2j*pi*j*j/L) for j in range(L)]
        self.assertAlmostEqual(abs(sum(char)), 0)
        q = exp(-pi*20/L).real
        self.assertLess(4*q/(1-q)**2, 1/2000)
        # Geometric tail per axis after retaining 0 and +/-1.
        main = 1+2*q*char[1]
        tail = 2*q**4/(1-q)
        self.assertLess(abs(main**width-1)+2*abs(main)*tail+tail**2, 1/2000)
        for j in (0, energy):
            phase = sum(exp(2j*pi*a*(j-energy)/L) for a in range(L))/L
            self.assertAlmostEqual(abs(phase-int(j == energy)), 0)

    def test_pricing(self) -> None:
        def read(path: Path) -> list[dict[str, str]]:
            with path.open(newline="") as source:
                return list(csv.DictReader(source))

        data = read(Path(__file__).with_name("spectrum.csv"))
        old = read(NOTES/"244_code"/"audit.csv")
        for row, saved, baseline in zip(rows(0, 2, 5, 3), data, old, strict=True):
            self.assertEqual({k: str(v) for k, v in row.items()}, saved)
            for k in ("p", "b", "term", "part", "cap"):
                self.assertEqual(saved[k], baseline[k])
            for k in ("dimension", "lower", "upper"):
                self.assertEqual(saved["old_"+k], baseline[k])
            self.assertLess(int(saved["upper"]), int(saved["old_lower"]))
            self.assertGreater(int(saved["shift"]), 1 << 116)
            self.assertGreater(int(saved["old_shift"]), 1 << 248)


if __name__ == "__main__":
    unittest.main()
