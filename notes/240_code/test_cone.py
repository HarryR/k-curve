"""Section 5 reflection and Section 6 parity change, without expanding a cone."""
from math import isqrt
from unittest import TestCase

if __package__:
    from .bounds import Query, exponents, triangular
    from .toy import models
else:
    from bounds import Query, exponents, triangular
    from toy import models


def reflect(b: int, ell: int, k: int) -> tuple[int, int]:
    return 1-ell, k+b*(2*ell-1)


def odd_digits(coeff: list[int], z: int, tail: tuple[int, ...]) -> tuple[int, ...]:
    parity = sum((c % 2)*x for c, x in zip(coeff[1:], tail, strict=True))
    return (1+2*z-parity, *tail)


class ConeTests(TestCase):
    def test_zero_slice_in_raw_forms(self) -> None:
        # Here b is the multiplier in our one-link Forms, not the curve coefficient.
        for curve in models():
            q = Query.for_model(curve)
            b = curve.order
            last = (isqrt(8*q.cutoff+1)-1)//2
            self.assertLessEqual(triangular(last+1), q.cutoff)
            self.assertGreater(triangular(last+2), q.cutoff)
            for j in (0, 1, last):
                stop = b*(2*j+1)
                for k in (0, stop-1, stop, q.cutoff**2):
                    with self.subTest(b=b, j=j, k=k):
                        ell, other = reflect(b, -j, k)
                        self.assertEqual(reflect(b, ell, other), (-j, k))
                        self.assertEqual(other >= 0, k >= stop)
                        w = k-b*j
                        self.assertEqual(w, b*ell+other)
                        self.assertEqual(-b*j <= w < b*(j+1), other < 0)
                        if other < 0:
                            self.assertLessEqual(abs(w), 4*q.cutoff)
                            continue
                        # Both have chi=+1. Check every exponent in the product.
                        low, high, theta = q.radix//2, -1, 1
                        left = exponents(q, low, high, theta, -j, 0, k)
                        right = exponents(q, low, high, theta, ell, 0, other)
                        self.assertEqual(left._replace(sign=right.sign), right)
                        self.assertEqual((right.sign-left.sign) % 2, 1)

    def test_odd_coordinate_in_shells(self) -> None:
        # One and two levels of y = sum B^i (v_i + A w_i) + B^g z.
        # The free parity coordinate replaces v_0. All other L digits negate.
        radix = Query.for_model(next(models())).radix
        a = isqrt(radix-1)
        self.assertEqual(a*a+1, radix)
        for levels in (1, 2):
            coeff = [c for i in range(levels) for c in (radix**i, a*radix**i)]
            coeff.append(radix**levels)
            # Both digit maps are affine. Zero and the unit vectors suffice.
            for i in range(-1, len(coeff)):
                free, *remaining = (int(i == j) for j in range(len(coeff)))
                rest = tuple(remaining)
                before = odd_digits(coeff, free, rest)
                after = odd_digits(coeff, -1-free, tuple(-x for x in rest))
                self.assertEqual(after, tuple(-x for x in before))
                L = sum(c*x for c, x in zip(coeff, before, strict=True))
                self.assertEqual(L % 2, 1)
                self.assertEqual((-L+1)//2, 1-(L+1)//2)
