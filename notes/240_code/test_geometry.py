"""Exact finite checks for note 240. No curve data or external dependencies."""
from fractions import Fraction as Q
from math import gcd
from typing import TypeAlias
from unittest import TestCase, main

Matrix: TypeAlias = tuple[tuple[Q, ...], ...]


def transpose(a: Matrix) -> Matrix:
    return tuple(zip(*a))


def mul(a: Matrix, b: Matrix) -> Matrix:
    return tuple(tuple(sum((x*y for x, y in zip(row, col, strict=True)), Q())
                       for col in transpose(b)) for row in a)


def blocks(a: Matrix, b: Matrix, c: Matrix, d: Matrix) -> Matrix:
    return tuple(x+y for x, y in zip(a+c, b+d, strict=True))


def negate(a: Matrix) -> Matrix:
    return tuple(tuple(-x for x in row) for row in a)


class Geometry(TestCase):
    def test_child_products_lose_common_phase(self) -> None:
        # Gaussian integers small enough for exact complex products.
        children = (0j, 2+3j, -1j, -1+2j)
        pivot = max(range(len(children)), key=lambda i: abs(children[i]))
        column = tuple(z*children[pivot].conjugate() for z in children)
        for phase in (1, -1, 1j, -1j):
            rotated = tuple(phase*z for z in children)
            anchor = rotated[pivot].conjugate()
            self.assertEqual(tuple(z*anchor for z in rotated), column)
            self.assertEqual(sum(rotated)*anchor, sum(column))
            self.assertEqual(sum(rotated), phase*sum(children))
            self.assertEqual(sum(rotated) == sum(children), phase == 1)

    def test_symplectic_identity(self) -> None:
        # A nondiagonal metric. Use shears which need not commute with it.
        zero = ((Q(0), Q(0)), (Q(0), Q(0)))
        eye = ((Q(1), Q(0)), (Q(0), Q(1)))
        j = blocks(zero, eye, negate(eye), zero)
        b = ((Q(2), Q(-1)), (Q(-1), Q(2)))
        inverse = ((Q(2, 3), Q(1, 3)), (Q(1, 3), Q(2, 3)))
        metric = blocks(b, zero, zero, inverse)
        for x, y, z in ((0, 0, 0), (1, -1, 1), (-1, 1, 0), (0, 1, 0)):
            d = ((Q(x, 2), Q(y, 3)), (Q(y, 3), Q(z, 5)))
            f = blocks(eye, zero, negate(d), eye)
            h = mul(mul(transpose(f), metric), f)
            self.assertEqual(mul(mul(transpose(f), j), f), j)
            self.assertEqual(mul(mul(h, j), h), j)
        # A nonsymmetric lower block still gives determinant one.
        bad = blocks(eye, zero, ((Q(0), Q(1)), (Q(0), Q(0))), eye)
        self.assertNotEqual(mul(mul(transpose(bad), j), bad), j)

    def test_intersection_indices(self) -> None:
        # The gcd of the maximal minors of [diag(a,b) | mI] is the
        # index of its column span. Divide m^2 by it to get the image size.
        for m, a, b in ((9, 0, 0), (12, 0, 5), (18, 6, 9), (101, 4, -7)):
            index = gcd(a*b, a*m, b*m, m*m)
            self.assertEqual(m*m//index, Q(a, m).denominator*Q(b, m).denominator)

    def test_same_geometry_different_phase(self) -> None:
        # The involution pairs equal lengths with opposite signs on every shell.
        for x, y in ((0, 0), (-1, 0), (3, -5), (-13, 23)):
            partner = -1-x
            self.assertEqual((2*x+1)**2+4*y*y, (2*partner+1)**2+4*y*y)
            self.assertNotEqual(partner % 2, x % 2)
            self.assertEqual(-1-partner, x)


if __name__ == "__main__":
    main()
