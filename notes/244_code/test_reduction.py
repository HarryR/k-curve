"""Exact midpoint moments, terminal substitutions and schedule comparisons."""
from __future__ import annotations

import csv
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
from unittest import TestCase

if __package__:
    from .audit import rows
    from .deep import floor
    from .midpoint import Grid, plan, weight
    from .probe import check
    from .reduction import pins, reduce_box, step
else:
    from audit import rows
    from deep import floor
    from midpoint import Grid, plan, weight
    from probe import check
    from reduction import pins, reduce_box, step


class Midpoints(TestCase):
    def test_shared_weights(self) -> None:
        for n in range(1, 9):
            weights = [weight(n, j) for j in range(1, n+1)]
            self.assertEqual(sum(weights), 1)
            self.assertLess(sum(map(abs, weights)), 8**n)
            for degrees in product(range(2*n), repeat=2):
                if sum(degrees) >= 2*n:
                    continue
                # Exact integral on [0,1]² and the common-grid approximation.
                exact = prod(F(1, k+1) for k in degrees)
                estimate = F(0)
                for j, w in enumerate(weights, 1):
                    estimate += w*prod(sum(F(2*i+1, 2*j)**k for i in range(j))/j
                                       for k in degrees)
                self.assertEqual(exact, estimate)

    def test_signed_grid_and_center(self) -> None:
        grid = Grid(2, 6, 7, 0)
        for j in range(1, grid.nodes+1):
            for k in range(j):
                self.assertEqual(grid.offset(j, k-j//2), F((2*k+1)*grid.length, 2*j))
            self.assertEqual(grid.coefficient(j, 0), -grid.coefficient(j, 1))
            self.assertEqual(grid.coefficient(j, 2), grid.coefficient(j, 0))
            # Restrict the full (z,k) quadratic to an affine line. Third differences vanish.
            values = [grid.exponent(j, (F(i-2, 3), F(2*i+1, 5)), (2*i+3, -i))
                      for i in range(4)]
            self.assertEqual(values[3]-3*values[2]+3*values[1]-values[0], 0)
        result, direct = check(((F(1, 3), F(-2, 3)), (F(-1), F(-1, 2))), 6, 64)
        self.assertLess(abs(result-direct), 1e-14)

    def test_precision(self) -> None:
        for d, P, b in ((1, 0, 0), (2, 19, 2), (63, 4096, 31)):
            grid = plan(d, P, b)
            D, N = grid.length, grid.nodes
            self.assertGreaterEqual(4*(D//2-1)**2, P+b+d+16)
            self.assertLessEqual((2*D)**d, 1 << (N-20*d*D**2-P-b-16))
            self.assertLessEqual((2*D)**d, 1 << (grid.box_bits-P-3*N-16))

    def test_pins(self) -> None:
        ends = (-2, 3)
        target = (3, 5)
        m = len(ends)
        for depth in range(4):
            for layers in product(tuple(product((False, True), repeat=m)), repeat=depth):
                p = pins(ends, layers, target)
                free = tuple(range(10, 10+2*m*depth))
                z = p.expand(free)
                y = [x-e for x, e in zip(z[:m], ends)]
                for j, layer in enumerate(layers):
                    for i, keep in enumerate(layer):
                        if not keep:
                            y[i] = z[(2*j+2)*m+i]
                self.assertEqual(tuple(y), target)
                self.assertEqual(tuple(v for i, v in enumerate(z) if i not in p.fixed), free)

    def test_step_bound(self) -> None:
        for m in (1, 2, 63):
            for W in (1, 32, 33, 1024, 10**12):
                layer = step(m, W)
                T, H, radius = layer.modulus, layer.cutoff, layer.radius
                need = F(T*H)+F(2*m*W**2, T**2)+F(2*H, T)
                self.assertLessEqual(need, m*radius**2)
                self.assertGreater(need, m*(radius-1)**2)
                self.assertGreaterEqual(radius**5, W**3)
            grid = plan(m, 0, 0)
            for target in (1, 1024, 20000):
                result = reduce_box(grid, target)
                self.assertEqual(result.added_dimension, 2*m*len(result.steps))
                self.assertLessEqual(result.radius**2, 4*41**5)

    def test_reprice(self) -> None:
        with Path(__file__).with_name("audit.csv").open(newline="") as f:
            saved = list(csv.DictReader(f))
        self.assertEqual(len(saved), 136)
        for row, record in zip(rows(), saved, strict=True):
            self.assertEqual({k: str(v) for k, v in row.items()}, record)
            self.assertLessEqual(row["radius"], row["old_radius"])
            self.assertEqual(row["steps"], 2)
            self.assertLess(row["upper"]*2**535, row["old_lower"])
            self.assertLess(row["dimension"], row["old_dimension"])
        for split, old in zip(saved[::2], saved[1::2], strict=True):
            self.assertGreater(int(split["lower"]), int(old["upper"]))

    def test_deep(self) -> None:
        for bits, before, after in ((16000, 3038, 1054), (16384, 3088, 1072)):
            info = floor(bits)
            self.assertEqual((info.old_steps, info.new_steps), (9, 3))
            self.assertEqual((info.old_dimension, info.new_dimension), (before, after))
