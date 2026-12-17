"""Curve-independent Gaussian identities, with no direct summation reference."""
from fractions import Fraction as F
from unittest import TestCase

if __package__:
    from .gaussian import column, linear, theta
else:
    from gaussian import column, linear, theta


class GaussianTests(TestCase):
    def test_parity_and_gram_column(self) -> None:
        # Shifting by half a turn preserves the even child and negates the odd.
        for a, c, l in ((F(1, 3), F(1, 7), F(1, 4)), (F(5, 7), F(2, 9), F(7, 10))):
            parent = theta(a, c, l)
            shifted = theta(a, c, (l+F(1, 2)) % 1)
            even = theta(4*a, 4*c % 1, 2*l % 1)
            self.assertLess(abs(parent+shifted-2*even), 1e-11)
            self.assertLess(abs(column(a, c, l, 0)-abs(even)**2), 1e-11)
            self.assertLess(abs(column(a, c, l, 1)-(parent-shifted)*even.conjugate()/2),
                            1e-11)

    def test_poisson_reciprocity(self) -> None:
        for a in (F(1, 3), F(3, 4), F(5, 3)):
            self.assertLess(abs(theta(a, F(0), F(0)) -
                                theta(1/a, F(0), F(0))/float(a)**0.5), 1e-11)

    def test_tied_minima_cancel(self) -> None:
        self.assertLess(abs(linear(F(1), F(0), F(1, 2), F(0), F(1, 2), F(0))), 1e-12)
