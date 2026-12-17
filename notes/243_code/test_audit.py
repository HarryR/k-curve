"""Integer checks for the Section 9 expansion and cap comparison."""
from __future__ import annotations

import csv
from itertools import product
from pathlib import Path
from unittest import TestCase

if __package__:
    from .audit import rows
    from .summary import deep_group
    from .windows import fifth_root, log_ceiling, scales, schedule
else:
    from audit import rows
    from summary import deep_group
    from windows import fifth_root, log_ceiling, scales, schedule


class Audit(TestCase):
    def test_deep_group(self) -> None:
        self.assertEqual(deep_group(16384), (63, 8, 2709, 5418, 10836))
        self.assertEqual(deep_group(16000), (62, 8, 2666, 5332, 10664))
        self.assertIsNone(deep_group(8))

    def test_shared_diagonals(self) -> None:
        # Independent finite-support check of the change of variables and signs.
        for s in (1, 2, 3):
            points = list(product(range(-1, 2), repeat=s))
            values = {z: complex(i-2, i*i-3) for i, z in enumerate(points)}
            def parity(z: tuple[int, ...]) -> int:
                return sum((v % 2) << j for j, v in enumerate(z))

            children = [0j]*(1 << s)
            for z, value in values.items():
                children[parity(z)] += value
            shared = [0j]*(1 << s)
            for u, v in product(points, repeat=2):
                x = tuple(a+b for a, b in zip(u, v))
                y = tuple(a-b for a, b in zip(u, v))
                weight = values.get(x, 0j)*values.get(y, 0j).conjugate()
                for rho in range(1 << s):
                    shared[rho] += (-1)**((rho & parity(y)).bit_count())*weight
            for j in range(s):
                for a in range(1 << s):
                    b = a ^ (1 << j)
                    if a < b:
                        shared[a], shared[b] = shared[a]+shared[b], shared[a]-shared[b]
            self.assertEqual(shared, [(1 << s)*z*z.conjugate() for z in children])

    def test_ceilings(self) -> None:
        for a in (1, 2, 3, 40, 127, 2**100):
            for x in (a**5-1, a**5, a**5+1):
                y = fifth_root(x)
                self.assertLessEqual(x, y**5)
                self.assertGreater(x, (y-1)**5)
            self.assertEqual(log_ceiling(a), (a-1).bit_length())
        self.assertEqual(scales(1, 16), 11)
        with self.assertRaises(ValueError):
            schedule((), 0, 0)

    def test_inner_paths(self) -> None:
        for d in (1, 2):
            rec = schedule((1,)*d, 0, 0)
            self.assertEqual(rec.a0, 16)
            m = 2*d
            W = 2*rec.box
            paths = 1+m*rec.box**2
            for i in range(rec.steps):
                self.assertGreater(3**i*log_ceiling(2*rec.box), 5**i)
                A = 2*((fifth_root(W)+1)//2)
                T = A*A+1
                H = m*(4*T)**2//12
                paths *= sum((H+1)*(T*H+1 if any(word) else 1)
                             for word in product(range(3), repeat=m))
                W = fifth_root(40**5*W**3)
            self.assertLessEqual(3**rec.steps*log_ceiling(2*rec.box), 5**rec.steps)
            self.assertEqual((paths, W), (rec.paths, rec.radius))
            self.assertGreaterEqual(rec.radius, 10**4)
        t = schedule((1,), 0, 0)
        self.assertEqual(t.sign_terms, 19857312592920)
        self.assertEqual(t.steps, 8)
        self.assertGreater(t.sign_terms*t.paths*10001**2, 2**605)

    def test_reproduce(self) -> None:
        root = Path(__file__).resolve().parent
        with (root/"audit.csv").open(newline="") as f:
            saved = list(csv.DictReader(f))
        with (root.parent/"242_code"/"blocks.csv").open(newline="") as f:
            previous = {(r["p"], r["b"], r["term"], r["part"], r["cap"]): r
                        for r in csv.DictReader(f)}
        for fresh, row in zip(rows(0, 2, 5, 3), saved, strict=True):
            self.assertEqual({k: str(v) for k, v in fresh.items()}, row)
            old = previous[tuple(row[k] for k in ("p", "b", "term", "part", "cap"))]
            self.assertEqual(old, {k: row[k] for k in old})
        self.assertEqual(len(saved), 136)
        pairs = list(zip(saved[::2], saved[1::2], strict=True))
        for col, wins in (("proxy_squared", 64), ("sign_terms", 3)):
            self.assertEqual(sum(int(x[col]) < int(y[col]) for x, y in pairs), wins)
        for x, y in pairs:
            self.assertGreater(int(x["shared_minimum"]), int(y["shared_minimum"]))
            self.assertGreater(int(x["gaussian_lower"]), 2**62*int(y["gaussian_upper"]))
