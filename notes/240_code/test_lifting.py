"""Bounded prime-ring checks of Section 7, independent of the shell construction."""
from unittest import TestCase

if __package__:
    from .bounds import triangular
    from .lifting import interpolate, recover, split_denominator
    from .toy import models
else:
    from bounds import triangular
    from lifting import interpolate, recover, split_denominator
    from toy import models


class LiftingTests(TestCase):
    def test_shift_interpolate_and_divide(self) -> None:
        # Reverse the pair from cost.tex. V = (1+2t)^-1 through degree two.
        # z^2 = z + 2*binom(z,2) gives two shifted pairs. E is zero.
        unit = (1, -2, 4)
        cutoff = len(unit)-1
        bound = 1
        shift = bound**2+1
        pairs = 2
        count = 1+3*cutoff*pairs*shift

        def shifted(t: int, z: int, modulus: int) -> int:
            v = sum(a*t**i for i, a in enumerate(unit))
            inverse = 1+2*t
            square = 1-4*t+12*t*t  # [V^2]_K
            inverse_square = 1+4*t+4*t*t
            return (pow(v, z+shift, modulus)*pow(inverse, shift, modulus)
                    *pow(square, triangular(z)+shift, modulus)
                    *pow(inverse_square, shift, modulus)) % modulus

        for p in sorted({curve.p for curve in models()}):
            self.assertLessEqual(count, p-1)
            for denominator in (1, p, 2*p**2):
                with self.subTest(p=p, denominator=denominator):
                    prime_part, _ = split_denominator(p, denominator)
                    modulus = p*prime_part
                    # Two copies of the same low series, total mass D_w.
                    # This tests the Section 7 hypothesis, not a shell table.
                    samples = [(t, (shifted(t, 1, modulus)
                                    +(denominator-1)*shifted(t, -1, modulus)) % modulus)
                               for t in range(1, count+1)]
                    if denominator % p == 0:
                        self.assertNotEqual(samples[1][1] % p, 0)
                        with self.assertRaises(ValueError):
                            recover([samples[1][1]], p, denominator)
                    polynomial = interpolate(samples, modulus)
                    low = polynomial[:cutoff+1]
                    self.assertEqual(low, [denominator*a % modulus for a in unit])
                    self.assertEqual(recover(low, p, denominator), [a % p for a in unit])

    def test_unit_nodes_need_distinct_residues(self) -> None:
        p = next(models()).p
        with self.assertRaises(ValueError):
            interpolate([(1, 0), (1+p, 0)], p**2)
