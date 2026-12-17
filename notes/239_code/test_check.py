"""Published and note-239 regression expectations, separate from discovery."""
from contextlib import redirect_stdout
from io import StringIO
from unittest import TestCase

if __package__:
    from . import check
else:
    import check


class Note239Tests(TestCase):
    def test_default_sweep(self) -> None:
        fixtures = list(check.curves(128, 255))
        self.assertEqual(len(fixtures), 10)
        self.assertEqual(sum(len(c.points) for c in fixtures), 1950)
        with redirect_stdout(StringIO()):
            for curve in fixtures:
                with self.subTest(p=curve.p, b=curve.b):
                    self.assertEqual(check.check_curve(curve), 0)

    def test_invalid_inputs(self) -> None:
        for p, b in [(15, 1), (11, 1), (13, 0), (13, 13)]:
            self.assertEqual(list(check.curves(p, p, b)), [])

    def test_shell_degrees(self) -> None:
        with redirect_stdout(StringIO()):
            for shell, degrees in [(check.Shell("G", 13, 5), (8, 19)),
                                   (check.Shell("E", 13, 3), (6, 11))]:
                for width, degree in enumerate(degrees, start=2):
                    with self.subTest(shell=shell, width=width):
                        weights = check.check_shell(shell, width, degree)
                        self.assertEqual(max(weights), degree)

    def test_carry_counts(self) -> None:
        with redirect_stdout(StringIO()):
            stats = check.check_carries(check.Shell("E", 13, 3), 11)
        self.assertEqual(dict(stats), dict(targets=2197, negative=1996,
                                          distinct_tops=1964, one_top_fails=2073))
