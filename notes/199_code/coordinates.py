"""Exhaustive checks for note 199. Run python3 -m notes.199_code.coordinates."""
from collections import Counter
from math import gcd, lcm

from draft import Eis, EisensteinCover, SexticQuotient, SexticTour


def orbit(curve, mark, length):
    points = []
    point = mark
    for _ in range(length):
        points.append(point)
        point = curve.add(point, point)
    assert point == mark and len(set(points)) == length
    return points


def observations(curve, mark):
    tour = SexticTour.for_step(curve, 2)
    length = tour.period * tour.laps
    points = orbit(curve, mark, length)
    quotient = SexticQuotient(curve)
    rows = {
        "signed": points,
        "x": [x for x, y in points],
        "y": [y for x, y in points],
        "r": [quotient.read(quotient.start(P)) for P in points],
    }
    for name, size in zip(rows, (1, 2, 3, 6)):
        period = length // gcd(length, size)
        values = rows[name]
        assert len(set(values)) == period
        assert values == values[:period] * (length // period)
    return rows


def check():
    cover = EisensteinCover(Eis(47, -54), marks=((50, 5), (1, 43)))
    outer = observations(cover.pair.curve, cover.marks[0])
    inner = observations(cover.pair.companion, cover.marks[1])
    assert (len(outer["signed"]), len(inner["signed"])) == (48, 39)
    for a, left in outer.items():
        for b, right in inner.items():
            period = lcm(len(set(left)), len(set(right)))
            counts = Counter((left[n % 48], right[n % 39]) for n in range(624))
            assert len(counts) == period and set(counts.values()) == {624 // period}
            print(a, b, period, "distinct pairs")

    y_index = {y: i for i, y in enumerate(outer["y"][:16])}
    x_index = {x: i for i, x in enumerate(inner["x"])}
    assert (len(y_index), len(x_index)) == (16, 39)
    for n in range(624):
        _, y = outer["signed"][n % 48]
        x, _ = inner["signed"][n % 39]
        i, j = y_index[y], x_index[x]
        assert (273*i + 352*j) % 624 == n


if __name__ == "__main__":
    check()
