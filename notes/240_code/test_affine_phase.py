"""Bounded affine checks. The separate profile census retains the full sweep."""
from unittest import TestCase, main

if __package__:
    from .affine_phase import Profile, recover
    from .toy import Point, add, models, on_curve
else:
    if __name__ == "__main__":
        import sys
        from pathlib import Path
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from affine_phase import Profile, recover
    from toy import Point, add, models, on_curve


def slopes(p: int, point: Point) -> tuple[int, int]:
    twice = add(p, point, point)
    if twice is None:
        raise ValueError("doubling returned infinity")
    return point[1]*pow(point[0], -1, p) % p, twice[1]*pow(twice[0], -1, p) % p


class PhaseTests(TestCase):
    def test_supplied_point_pair(self) -> None:
        for c in models():
            for point in (c.base, c.target):
                self.assertEqual(recover(c.p, c.b, *slopes(c.p, point)), point)

    def test_note_229(self) -> None:
        # Published collision. Read the two slopes directly at each witness.
        p, b = 79, 3
        root = pow(-3, (p+1)//4, p)
        beta = max((r-1)*pow(2, -1, p) % p for r in (root, -root))
        h = Profile(30, 14, 55, 39)
        for point, expected in [((25, 67), 48), ((57, 39), 13)]:
            self.assertTrue(on_curve(p, b, point))
            self.assertEqual(slopes(p, point), (h.slope(p, beta), expected))
            self.assertEqual(recover(p, b, h.slope(p, beta), expected), point)

    def test_aligned_chords(self) -> None:
        for c in models():
            p, b = c.p, c.b
            first = recover(p, b, *slopes(p, c.base))
            ratio = c.target[0]*pow(c.base[0], -1, p) % p
            x = first[0]*ratio % p
            second = x, slopes(p, c.target)[0]*x % p
            self.assertEqual((first, second), (c.base, c.target))
            self.assertEqual(add(p, first, second), add(p, c.base, c.target))

    def test_even_order_exception(self) -> None:
        # Two witnesses from the recorded census suffice to prove nonuniqueness.
        p, b = 139, 8
        for point in ((25, 75), (122, 88)):
            self.assertTrue(on_curve(p, b, point))
            self.assertEqual(slopes(p, point), (3, 2))
        with self.assertRaises(ValueError):
            recover(p, b, 3, 2)


if __name__ == "__main__":
    main()
