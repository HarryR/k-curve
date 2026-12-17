"""Section 6 images through the prescribed cutoff and their Section 7 lifts."""
from math import gcd, isqrt, prod
from unittest import TestCase

if __package__:
    from .groups import groups
    from .lifting import lift_group
    from .manuscript import Sphere, prepare
    from .shells import Shell, _eliminate, shell_tables
    from .toy import models
else:
    from groups import groups
    from lifting import lift_group
    from manuscript import Sphere, prepare
    from shells import Shell, _eliminate, shell_tables
    from toy import models


def total_weight(table: Shell) -> int:
    """Sum all labels at once via the ordinary sum-of-squares generating function."""
    end = max(i for i, c in enumerate(table.numerators) if c)
    counts = [1]+[0]*end
    for _ in range(2*table.width):
        counts = [counts[j]+2*sum(counts[j-i*i] for i in range(1, isqrt(j)+1))
                  for j in range(end+1)]
    return sum(n*table.numerators[j] for j, n in enumerate(counts))


class ShellTests(TestCase):
    def test_full_truncation_detects_late_pivot(self) -> None:
        # Identical through degree one, independent at the final coefficient.
        images = {(0,): 1, (1,): 1+(1 << 24)}
        keep, rows = _eliminate(images, slots=4, bits=8, mass=2)
        self.assertEqual(keep, images)
        self.assertEqual(set(rows), {0, 3})

    def test_cleared_mass_and_prime_precision(self) -> None:
        wider = set()
        seen = set()
        for curve in models():
            plan = prepare(Sphere(curve, 0, 2, 5))
            for term in plan.terms:
                for group in groups(plan, term):
                    lift = lift_group(group)
                    self.assertEqual(tuple(t.width for t in lift.levels), group.level_widths)
                    self.assertEqual(lift.denominator, prod(t.denominator for t in lift.levels))
                    mass = 1
                    labels = 1
                    for t, row in zip(lift.levels, lift.tables, strict=True):
                        self.assertEqual(row, tuple(c % lift.modulus for c in t.numerators))
                        self.assertEqual(t.cutoff, t.width*(4*t.radix)**2//12)
                        self.assertLessEqual(t.rank, t.cutoff+1)
                        self.assertEqual(gcd(t.denominator, *t.numerators), 1)
                        if (t.radix, t.width) not in seen:
                            self.assertEqual(total_weight(t), t.radix**t.width*t.denominator)
                            seen.add((t.radix, t.width))
                        labels *= t.radix**t.width
                        mass *= t.denominator*t.radix**t.width
                    self.assertEqual(lift.divide_low([mass % lift.modulus]), [labels % curve.p])
                    self.assertEqual(lift.modulus > curve.p, lift.denominator % curve.p == 0)
                    if lift.modulus > curve.p:
                        wider.add(curve)
                        self.assertTrue(any(x % curve.p for table in lift.tables for x in table))
                        with self.assertRaises(ValueError):
                            lift.divide_low([1])
        self.assertTrue(wider)

    def test_smaller_truncation_matches_projection(self) -> None:
        # Exercise the smaller Section 6 radix with its own level cutoffs.
        radix = 2**2+1
        shared = shell_tables(radix, 2)
        self.assertEqual(shared[0], shell_tables(radix, 1)[0])
        self.assertEqual(total_weight(shared[1]), radix**2*shared[1].denominator)
