"""Bounded checks of the alternative truncation and the node threshold."""
from unittest import TestCase

if __package__:
    from .check import extension, models, span
else:
    from check import extension, models, span
from lifting import interpolate, recover, split_denominator


class RegroupingTests(TestCase):
    def test_residue_boundary(self) -> None:
        for curve in models():
            q = curve.p
            for d in (1, 2, 3):
                self.assertEqual(extension(q, q**d-1), d)
                self.assertEqual(extension(q, q**d), d+1)

    def test_common_inverse_after_interpolation(self) -> None:
        # Note 240's two terms z=1,-1 with exponent z², split over two units.
        # U = [(1+t)(1-3t+7t²)]_2 = [(1+2t)^-1]_2.
        # For z and binom(z,2) the shifts are 2 and 1 respectively.
        cutoff = 2
        count = 1 + cutoff*(span((0,), 1, 1, 1)+span((0, 0), 1, 1, 1))
        for p in {curve.p for curve in models()}:
            self.assertLess(count, p)
            for d in (1, p, 2*p**2):
                power, _ = split_denominator(p, d)
                modulus = p*power
                samples = []
                for t in range(1, count+1):
                    u = 1-2*t+4*t*t
                    square = 1-4*t+12*t*t
                    value = u**3*square + (d-1)*u*square**2
                    samples.append((t, value % modulus))
                low = interpolate(samples, modulus)[:cutoff+1]
                # Restore U^-2 * (U²)^-1 = [(1+2t)^4]_2 before division.
                factor = (1, 8, 24)
                cleared = [sum(factor[j]*low[i-j] for j in range(i+1)) % modulus
                           for i in range(cutoff+1)]
                self.assertEqual(recover(cleared, p, d), [1, p-2, 4])
