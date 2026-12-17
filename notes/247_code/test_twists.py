"""Independent polynomial and deformation checks. No scalar index."""
from __future__ import annotations

import csv
import unittest
from math import gcd
from pathlib import Path

from sympy import Poly, Symbol, cyclotomic_poly, divisors

from audit import Row, audit, characters
from check import Trial, affine_error, annihilator, models, multiple, survivors
from contact import contact
from deformation import family
from sphere import projected_weights, rows, sphere_polynomial
from weighted import certificates


def compare(name: str, data: list[Row]) -> None:
    with Path(__file__).with_name(name).open(newline="") as source:
        expected = list(csv.DictReader(source))
    if expected != [{k: str(v) for k, v in row.items()} for row in data]:
        raise AssertionError(name)


class TwistTests(unittest.TestCase):
    def test_moving_family(self) -> None:
        for curve in models():
            p, b = curve.p, curve.b
            s, gamma, r = family(p, b)
            for a, expected in zip((s, gamma, r), ((0, -1, 307-b),
                                    (1, -59, 8400-307+b), (0, -10, 1690)), strict=True):
                self.assertEqual(a.a[:3], tuple(x % p for x in expected))

    def test_first_rotations_by_division_polynomial(self) -> None:
        c = next(models())
        m = Trial(c, 0, 2, 5, levels=3).params.B
        q = multiple(c.p, c.base, m)
        assert q
        beta = annihilator(c).beta
        for n in (c.p-1, c.p+1):
            h = contact(c.p, c.b, c.base[0], q[0], m, n, beta)
            for fs in (h.rotations, h.nonsquares):
                for f in fs:
                    for hit in survivors(f, h.scale, c, m, n):
                        self.assertEqual(hit.degree, 2)

    def test_nodal_multiplication(self) -> None:
        for c in models():
            params = Trial(c, 0, 2, 5, levels=3).params
            for m in (params.B, params.Y):
                q = multiple(c.p, c.base, m)
                assert q
                # At S=0 the normalized division recurrence is also valid on
                # a smooth point of the nodal fibre. Use a primitive input.
                from sympy import primitive_root
                u = int(primitive_root(c.p))
                def x(z: int) -> int:
                    return z*pow(1-z, -2, c.p) % c.p
                err = affine_error(c.p, c.b, m, x(u), c.base[0],
                                   x(pow(u, m, c.p)), q[0])
                self.assertEqual(err.a[0], 0)

    def test_character_divisibility(self) -> None:
        z = Symbol("z")
        data = list(characters(3))
        compare("characters.csv", data)
        for row in data:
            b, n = int(row["multiplier"]), int(row["N"])
            p = int(row["p"])
            g = Poly(sum(z**i for i in range(b)), z, modulus=p)
            roots = g.gcd(Poly(z**n-1, z, modulus=p))
            self.assertEqual(roots.degree(), row["constant_zeros"])
            for d in divisors(gcd(n, b)):
                if d > 1:
                    self.assertTrue(roots.rem(Poly(cyclotomic_poly(d, z), z, modulus=p)).is_zero)
            missing = sum(all((j+1+k*n) % (b+1) == 0 for k in (0, 1)) for j in range(n))
            self.assertEqual(missing, row["missing_modes"])

    def test_sphere(self) -> None:
        for energy in (1, 5, 9, 13, 17):
            f = sphere_polynomial(energy)
            x, y = f.gens
            self.assertEqual(f.as_expr().subs(y, -x).expand(), 0)
        data = list(rows())
        compare("sphere.csv", data)
        self.assertEqual(len(data), 28)
        self.assertEqual(sum(r["degree"] == 2 for r in data), 27)

    def test_weighted_projection(self) -> None:
        for energy in (2, 5, 8, 17, 26, 29):
            self.assertEqual(projected_weights(energy, 3), 0)
        for energy in (1, 4, 9, 10):
            self.assertNotEqual(projected_weights(energy, 3), 0)

    def test_weighted_modes(self) -> None:
        with (Path(__file__).resolve().parents[1]/"246_code"/"modes.csv").open() as src:
            expected = {(int(r["p"]), int(r["curve_b"]), int(r["term"])):
                        (int(r["grade_zero"]), int(r["quotient_slots"]))
                        for r in csv.DictReader(src) if r["multipliers"]}
        data = list(certificates(3))
        self.assertEqual({(r.p, r.b, r.link): (r.multiplier, r.slots) for r in data}, expected)
        for r in data:
            # Bridge plus two endpoints on the first axis. The second
            # axis has only its bridge. Both include the quotient.
            self.assertEqual(r.scale, (4 if r.link == 0 else 2)*r.multiplier**2-1)
            self.assertEqual(r.degree, r.intercept-5*r.scale)

    def test_scale_audit(self) -> None:
        data = list(audit(3))
        compare("contact.csv", [r for r, _ in data])
        hits = [h for _, results in data for h in results]
        compare("exceptions.csv", hits)
        self.assertEqual(sum(int(r["first"]) for r, _ in data), 3525)
        self.assertEqual(len(hits), 18)
        for h in hits:
            self.assertEqual(h["degree"], 3)
            p, b = int(h["p"]), int(h["b"])
            self.assertNotIn(pow(int(h["scale"]), 3, p), (1, pow(b, 3, p)))


if __name__ == "__main__":
    unittest.main()
