"""Enumerate rotation-equivariant sections of the nearest projection on toy grids.

python3 -Werror -m notes.124_code.matching --pi -7 3 --pin 14 36
"""
from argparse import ArgumentParser
from collections import Counter
from itertools import product

from draft import Eis, EisensteinCover
from draft.eisenstein import UNITS


class Matching:
    """The first label k belongs to the larger grid and the second a to the smaller."""

    def __init__(self, cover):
        self.cover = cover
        self.n, self.p = cover.rho.norm(), cover.pi.norm()
        if self.n <= self.p:
            raise ValueError("choose the orientation with the larger grid first (pi -> 1-conj(pi))")
        self.units = [cover.labels(u) for u in UNITS]
        self.sites = [Eis(k) % cover.rho for k in range(self.n)]
        self.forward = [cover.labels(z)[1] for z in self.sites]
        self.reverse = [cover.labels(Eis(a) % cover.pi)[0] for a in range(self.p)]
        self.fibers = [[] for _ in range(self.p)]
        for k, a in enumerate(self.forward):
            self.fibers[a].append(k)

    def sections(self, pins=()):
        """Enumerate right inverses preserving all six units and the two marks.

        Each pin (k, a) asks to select the larger-grid site k above site a.
        Search one choice per unit orbit. Invalid pairings yield no solutions.
        """
        n, p = self.n, self.p
        choices = {}
        for a in range(p):
            if a == min(v*a % p for _, v in self.units):
                choices[a] = self.fibers[a]
        for k, a in ((1, 1), *pins):
            if not (0 <= k < n and 0 <= a < p) or self.forward[k] != a:
                return
            rep = min(v*a % p for _, v in self.units)
            choices[rep] = [i for i in choices[rep] if all(
                u*i % n == k for u, v in self.units if v*rep % p == a)]
        for selection in product(*choices.values()):
            g = [0]*p
            for a, k in zip(choices, selection):
                for u, v in self.units:
                    g[v*a % p] = u*k % n
            assert all(self.forward[k] == a for a, k in enumerate(g))
            assert all(g[v*a % p] == u*k % n for a, k in enumerate(g)
                       for u, v in self.units)
            yield g

    def score(self, g):
        """Total squared distance numerator, exact doubles, exact +1 steps."""
        return (sum(self.sites[k].norm() for k in g),
                sum(g[2*a % self.p] == 2*k % self.n for a, k in enumerate(g)),
                sum(g[(a+1) % self.p] == (k+1) % self.n for a, k in enumerate(g)))

    def point_pairs(self, g):
        """Generate the actual matched curve points in inner-label order."""
        return [self.cover.points(self.sites[k]) for k in g]


def check():
    period = Eis(47, -54)
    c = EisensteinCover(period, marks=((50, 5), (1, 43)))
    m = Matching(c)
    assert Counter(map(len, m.fibers)) == {1: 61, 2: 18}
    assert m.fibers[36] == [14, 75] and m.reverse[36] == 75
    assert m.forward == Matching(EisensteinCover(period)).forward
    options = list(m.sections())
    assert len(options) == 8
    assert len(list(m.sections([(14, 36)]))) == 4
    assert not list(m.sections([(14, 36), (75, 36)]))
    assert not list(m.sections([(14, 13)]))
    assert min(options, key=m.score) == m.reverse
    assert m.score(m.reverse) == (864, 19, 68)
    assert max(m.score(g)[1] for g in options) == 25
    for g in options:
        pairs = m.point_pairs(g)
        assert len({P for P, Q in pairs}) == len({Q for P, Q in pairs}) == 79
        assert pairs[1] == c.marks
        assert pairs[36] == (((25, 67) if g[36] == 14 else (41, 6)), (82, 92))
    other = Matching(EisensteinCover.from_pi(Eis(9, 29)))
    assert sum(other.forward[k] == a for a, k in enumerate(other.reverse)) == 655
    assert len(list(other.sections())) == 4


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pi", nargs=2, type=int, default=(-7, 3), metavar=("A", "B"))
    parser.add_argument("--pin", nargs=2, type=int, action="append", default=[], metavar=("K", "A"))
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        check()
        print("Matching checks passed")
    m = Matching(EisensteinCover.from_pi(Eis(*args.pi)))
    print(f"outer {m.n}, inner {m.p}, fiber sizes", dict(Counter(map(len, m.fibers))))
    mutual = sum(m.forward[k] == a for a, k in enumerate(m.reverse))
    print(f"mutual nearest pairs {mutual}/{m.p}")
    print("distance numerator | doubles | +1 steps | mutual nearest | selected orbit representatives (outer, inner)")
    count = 0
    for g in m.sections(args.pin):
        count += 1
        picked = [(k, a) for a, k in enumerate(g) if len(m.fibers[a]) > 1
                  and a == min(v*a % m.p for _, v in m.units)]
        print(*m.score(g), g == m.reverse, picked, sep=" | ")
    print("admissible sections", count)
