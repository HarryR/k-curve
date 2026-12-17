"""Regression checks for the three isolated questions in note 241."""
from math import isqrt
from unittest import TestCase

if __package__:
    from .annihilator import FourNet, annihilator, experiment, models, path
    from .lattices import digit_check, parity_ranks
else:
    from annihilator import FourNet, annihilator, experiment, models, path
    from lattices import digit_check, parity_ranks


class Proposals(TestCase):
    def test_two_directions(self) -> None:
        for c in models():
            with self.subTest(p=c.p, b=c.b):
                data = experiment(c)
                self.assertGreaterEqual(data["hit"], 2)
                self.assertGreater(data["miss"], 0)
                self.assertGreater(data["false_hits_without_phase"], 0)
                self.assertLess(data["depth"], data["integer_depth"])
                cm = annihilator(c)
                with self.assertRaises(ValueError):
                    FourNet(c, cm.turn(c.p, c.base), cm)
                for Y in (5, 17):
                    for step in path(cm, Y):
                        self.assertIn(step.axis, (0, 1))
                        self.assertEqual(step.odd % 2, 1)
                        self.assertLess(step.odd, Y)
                        self.assertLessEqual(Y**step.place, isqrt(4*c.order//3))

    def test_open_hexagon(self) -> None:
        for k in range(1, 7):
            B = 4**k+1
            ties, interior, edge, square = digit_check(B)
            self.assertEqual(ties, B+1)
            self.assertEqual(interior, 2)
            self.assertLess(edge, 0)
            self.assertLess(square, edge)

    def test_rational_obstruction(self) -> None:
        # A full rank witness excludes any rational certificate through H.
        B = 4**3+1
        H = 10*B
        self.assertEqual(parity_ranks(B, H, 5), [17, 141, 406, 574, H+2])
