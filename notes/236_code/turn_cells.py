"""Read a turn with quantized positions on the two marked toy tori."""
from collections import Counter, defaultdict
from functools import lru_cache
from importlib import import_module
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from draft import Eis, SeededWalk, EisensteinCover
from draft.eisenstein import TAU, ONE, W

compact = import_module("notes.235_code.compact_history")
slope = import_module("notes.80_code.chiral_powerset").slope


def column(curve, mark, period, grid):
    # As the point advances by its mark, its torus coordinate advances by 1/period.
    # Attach a rounded cell to [3]P, so the key is already the undivided point.
    step = curve.mul(3, mark)
    point, position = None, Eis(0)
    delta = grid*period.conj()
    n = period.norm()
    assert n == curve.order
    cells = {}
    while point not in cells:
        a, b = position.a // n, position.b // n
        best = min((Eis(x, y) for x in (a, a+1) for y in (b, b+1)),
                   key=lambda z: (position-n*z).norm())
        assert 3*(position-n*best).norm() <= n*n
        cells[point] = best.a % grid, best.b % grid
        position += delta
        position = Eis(position.a % (n*grid), position.b % (n*grid))
        point = curve.add(point, step)
    assert point is None and len(cells) == n
    return cells


def router(cover, grid):
    A = column(cover.pair.curve, cover.marks[0], cover.rho, grid)
    B = column(cover.pair.companion, cover.marks[1], cover.pi, grid)
    inverse = cover.period.conj()*pow(cover.modulus,-1,3)
    centers = []
    for a in range(3):
        shift = -(ONE+(1-a)*TAU)*inverse
        centers.append(grid*Eis(shift.a % 3, shift.b % 3))

    @lru_cache(None)
    def classify(i, j):
        distances = [((3*Eis(i, j)-center)%Eis(3*grid)).norm() for center in centers]
        return distances.index(min(distances)) if distances.count(min(distances)) == 1 else None

    def choose(point):
        i, j = A[point[0]]
        k, l = B[point[1]]
        return classify((i-k)%grid, (j-l)%grid)
    return choose, (A, B)


def conflict(rows, side):
    fibres = defaultdict(list)
    for (pt, sigma), turn in rows.items():
        if sigma == 0:
            fibres[pt[1-side]].append((pt[side], turn))
    edges = defaultdict(set)
    for group in fibres.values():
        for (p, i), (q, j) in combinations(group, 2):
            if i != j:
                edges[p].add(q)
                edges[q].add(p)
    clique = []
    remaining = set(edges) - {None}
    while remaining:
        best = max(remaining, key=lambda p: (len(edges[p] & remaining), p))
        clique.append(best)
        remaining &= edges[best]
    assert all(p in edges[q] for p, q in combinations(clique, 2))
    return clique


def controls(cover, fixture):
    rows = {}
    for point, group in fixture.items():
        for _, word in group:
            key = point, sum(word) % 3
            rows.setdefault(key, word[0])
            assert rows[key] == word[0]
    print('tagged parents', len(rows))
    for side in range(2):
        clique = conflict(rows, side)
        assert len(clique) >= (7, 8)[side]
        print('clique', side, clique)
    curves = cover.pair.curve, cover.pair.companion

    @lru_cache(None)
    def sector(p, i):
        if p is None:
            return None
        r = slope(curves[i], p)[0]*slope(curves[i], cover.marks[i])[0].conj()
        # The common turn acts as phi on A and phi squared on B.
        rotations = [r*W**((-j if i == 0 else j) % 3) for j in range(3)]
        return max(range(3), key=lambda j: (rotations[j].trace(), rotations[j].b))

    for kind in ("point", "third"):
        cells = defaultdict(set)
        for (p, s), turn in rows.items():
            q = p if kind == "point" else cover.pair.act(Eis(3), p, -1)
            cells[sector(q[0],0),sector(q[1],1),s].add(turn)
        assert all(len(a) == 3 for a in cells.values())
        print(kind, len(cells), "sector and phase combinations all admit three turns")

    for grid in (3, 5, 6, 9, 12):
        choose, (left, right) = router(cover, grid)
        buckets = defaultdict(set)
        result = Counter()
        for point, group in fixture.items():
            trit = group[0][1][0]
            assert all(word[0] == trit for _, word in group)
            buckets[left[point[0]], right[point[1]]].add(trit)
            answer = choose(point)
            result["tie" if answer is None else "right" if answer == trit else "wrong"] += 1
        print("grid", grid, "turns per bucket", Counter(map(len, buckets.values())),
              "nearest", result)
        if grid == 6:
            assert all(len(trits) == 1 for trits in buckets.values())


def reader(cover, choose, seeds):
    """Input after removing the observed fold, with that turn removed from the sum."""
    starts = {cover.points(s): s for s in seeds}
    assert len(starts) == len(seeds)
    pair = cover.pair
    minus_mark = pair.act(-ONE, cover.marks)

    def read(point, depth, phase):
        word = []
        for remaining in range(depth, 0, -1):
            turn = phase if remaining == 1 else choose(point)
            if turn is None:
                return None
            word.append(turn)
            base = pair.act(compact.tower.TURNS[-turn], point)
            point = pair.act(TAU, pair.add(base, minus_mark), -1)
            phase = (phase-turn) % 3
        return (starts[point], tuple(word)) if point in starts else None
    return read


def check_small():
    cover = SeededWalk(3).cover
    seeds = compact.compact_disk(21)
    fixture = compact.flat_fixture(cover, seeds, 4)
    controls(cover, fixture)
    choose, columns = router(cover, 12)
    read = reader(cover, choose, seeds)
    count = 0
    for point in product(*columns):
        for phase in range(3):
            expected = compact.matches(fixture.get(point, ()), None, phase)
            found = read(point, 4, phase)
            assert expected == (set() if found is None else {found})
            count += 1
    print("all parent and phase cases", count)
    witness = ((44, 5), (90, 27))
    pair = cover.pair
    base = pair.act(W**2, witness)
    parent = pair.act(TAU, pair.add(base, pair.act(-ONE, cover.marks)), -1)
    assert read(parent, 4, 0) == (Eis(-5, -4), (0, 1, 0, 2))


def repeat_check(curve, cells, grid):
    """Count distinct cell sequences. No scalar labels in this partition."""
    keys = {p: (v,) for p, v in cells.items()}
    sizes = [len(set(keys.values()))]
    while 4*curve.order >= 3*grid**2*4**(len(sizes)-1):
        keys = {p: (cells[p], *keys[curve.add(p, p)]) for p in cells}
        sizes.append(len(set(keys.values())))
    assert sizes[-1] == curve.order
    print("distinct signatures over successive doublings", sizes)


def check_layers(cover, cap, depth):
    grid = 16
    bound = compact.radius_squared(cap, depth)
    assert 4*bound*grid**2 < 3*cover.modulus*(grid-4)**2
    choose, columns = router(cover, grid)
    coarser, _ = router(cover, 12)
    errors = Counter()
    print("cells / point keys", [(len(set(col.values())), len(col)) for col in columns])
    for curve, cells in zip((cover.pair.curve, cover.pair.companion), columns):
        repeat_check(curve, cells, grid)
    # Forward oracle only. Cache point transitions separately on the two toy lines.

    @lru_cache(None)
    def children(side, p):
        curve = (cover.pair.curve, cover.pair.companion)[side]

        def phi(x):
            return curve.phi(x) if side == 0 else curve.phi(curve.phi(x))
        base = curve.add(cover.marks[side], curve.add(p, curve.mul(-1, phi(p))))
        return base, phi(base), phi(phi(base))

    counts = Counter()

    def visit(point, layer):
        for turn, q in enumerate(zip(children(0, point[0]), children(1, point[1]))):
            if layer >= 2:
                assert choose(q) == turn
                if coarser(q) != turn:
                    errors[layer] += 1
                counts[layer] += 1
            if layer < depth:
                visit(q, layer+1)

    seeds = compact.compact_disk(cap)
    for s in seeds:
        visit(cover.points(s), 1)
    for layer in range(2, depth+1):
        assert counts[layer] == len(seeds)*3**layer
    print("verified turns by layer", dict(counts), "grid 12 failures", dict(errors))


if __name__ == "__main__":
    check_small()
    check_layers(SeededWalk(3).cover, 21, 4)
    check_layers(EisensteinCover.from_primes(1483, 1447), 360, 7)
