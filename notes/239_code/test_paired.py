"""Finite lattice comparisons for the cross-references in note 239."""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
from unittest import TestCase

Pair = tuple[int, int]


def turn(z: Pair, modulus: int) -> Pair:
    x, y = z
    return -y % modulus, (x-y) % modulus


def profiles(a: int, degree: int, *, eisenstein: bool) -> dict[Pair, tuple[int, ...]]:
    """Compare the two forms on the same four coordinates and residue pairs."""
    radix = a*a+1
    counts = {z: [0]*(degree+1) for z in product(range(radix), repeat=2)}
    radius = isqrt(2*degree)
    for x, y, u, v in product(range(-radius, radius+1), repeat=4):
        norm = x*x+y*y+u*u+v*v
        if eisenstein:
            norm -= x*y+u*v
        if norm <= degree:
            counts[(x+a*u) % radix, (y+a*v) % radix][norm] += 1
    return {z: tuple(row) for z, row in counts.items()}


class PairedLabels(TestCase):
    def test_turn_and_quarter_turn(self) -> None:
        for a in (2, 4):
            radix = a*a+1
            original = profiles(a, 2, eisenstein=False)
            paired = profiles(a, 2, eisenstein=True)
            self.assertNotEqual(original[0, 1], original[turn((0, 1), radix)])
            for z, row in paired.items():
                self.assertEqual(row, paired[turn(z, radix)])
                self.assertEqual(row, paired[a*z[0] % radix, a*z[1] % radix])

    def test_published_radix(self) -> None:
        paired = profiles(2, 2, eisenstein=True)
        self.assertEqual(Counter(paired.values()),
                         {(1, 0, 0): 1, (0, 1, 1): 12, (0, 0, 2): 12})
        for c0, c1, c2 in paired.values():
            self.assertEqual(c0 + Fraction(c1+c2, 2), 1)
        self.assertEqual(sum(c0+c2 != 1 for c0, _, c2 in paired.values()), 12)

    def test_note_80_shells(self) -> None:
        # At the split radix 13 the first two unit orbits cover all nonzero labels.
        u = 3
        radix = u*u+u+1
        units = {sign * pow(u, i, radix) % radix for i in range(3) for sign in (-1, 1)}
        second = {(1-u)*x % radix for x in units}
        self.assertTrue(units.isdisjoint(second))
        self.assertEqual(units | second, set(range(1, radix)))
