"""Computation audit for the two small marked covers used in notes 142 and 234."""
from collections import Counter, defaultdict
from importlib import import_module
from itertools import product
from math import isqrt
from pathlib import Path
from random import Random
from statistics import median
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from draft import Eis, EisensteinCover, SeededWalk
from draft.eisenstein import ONE, TAU

tower = import_module("notes.232_code.frame_tower")
observations = import_module("notes.234_code.observations")


def radius_squared(cap, depth):
    """Integer norm bound. Round each radical upwards, then floor the square."""
    scale = 1 << 24
    radius = isqrt(cap * scale**2 - 1) + 1
    for _ in range(depth):
        radius = scale + isqrt(3 * radius**2 - 1) + 1
    return radius**2 // scale**2


def compact_disk(cap):
    side = isqrt(4*cap//3)
    return [Eis(a, b) for a, b in product(range(-side, side+1), repeat=2)
            if 0 < Eis(a, b).norm() <= cap]


def column_tables(cover):
    """Count each marked column separately, including the identity."""
    result = []
    for curve, mark in zip((cover.pair.curve, cover.pair.companion), cover.marks):
        point = None
        labels = {}
        for k in range(curve.order):
            labels[point] = k
            point = curve.add(point, mark)
        assert point is None and len(labels) == curve.order
        result.append(labels)
    return result


def lift_reader(cover, cap, depth):
    """Read the bounded lifts directly from a pair of supplied labels."""
    if depth < 2 or cap < 1:
        raise ValueError("need at least two folds and a positive seed norm cap")
    bound = radius_squared(cap, depth)
    period, size = cover.period, cover.modulus
    limit = isqrt(4*size*bound//3)
    # Enumerate z = raw + L*k. The outer turn fixes k modulo 3.
    inverse = period.conj() * pow(size, -1, 3)
    residues = [ONE + (1-turn)*TAU for turn in range(3)]

    def limb(x, residue):
        # -limit <= x + size*k <= limit and k == residue (mod 3).
        low = -((limit + x)//size)
        high = (limit - x)//size
        return range(low + (residue-low) % 3, high+1, 3)

    def lifts(i, j, tag):
        raw = cover.pi*i - cover.rho*j
        x = raw*period.conj()
        for turn in (range(3) if tag is None else (tag,)):
            k = (residues[turn]-raw)*inverse
            for a in limb(x.a, k.a):
                for b in limb(x.b, k.b):
                    z = raw + period*Eis(a, b)
                    if z.norm() <= bound:
                        yield z
    return lifts


def split_lift(z, depth, cap, phase):
    prefix = []
    for _ in range(depth-1):
        turn, z = tower.split(z)
        prefix.append(turn)
    choices = range(3) if phase is None else ((phase-sum(prefix)) % 3,)
    for turn in choices:
        seed = (tower.TURNS[-turn]*z - ONE) / TAU
        if 0 < seed.norm() <= cap:
            yield seed, (*prefix, turn)


def history_reader(cover, cap, depth, allowed=None):
    """Default support is the nonzero disk. An explicit subset uses centered seeds."""
    lifts = lift_reader(cover, cap, depth)
    if allowed is not None and any(not 0 < z.norm() <= cap for z in allowed):
        raise ValueError("seed outside the stated disk")

    def read(i, j, tag=None, phase=None):
        if tag not in (None, 0, 1, 2) or phase not in (None, 0, 1, 2):
            raise ValueError("expected a trit or None for each observation")
        return [(seed, word) for z in lifts(i, j, tag)
                for seed, word in split_lift(z, depth, cap, phase)
                if allowed is None or seed in allowed]
    return read


def point_reader(cover, cap, depth, allowed=None):
    columns = column_tables(cover)
    read = history_reader(cover, cap, depth, allowed)

    def lookup(point, tag=None, phase=None):
        return read(columns[0][point[0]], columns[1][point[1]], tag, phase)
    return lookup


def flat_index(cover, seeds, depth):
    """Compute each affine word once, then evaluate it on every seed label."""
    left, right = map(list, column_tables(cover))
    starts = [(s, *cover.labels(s)) for s in seeds]
    records = defaultdict(list)
    for word in product(range(3), repeat=depth):
        offset, linear = tower.compose(word)
        u, v = cover.labels(offset)
        a, b = cover.labels(linear)
        for seed, i, j in starts:
            point = left[(u+a*i) % len(left)], right[(v+b*j) % len(right)]
            records[point].append((seed, word))
    return records


def flat_fixture(cover, seeds, depth):
    """Independent forward grouping of signed rows using the actual point moves."""
    pair = cover.pair
    records = defaultdict(list)

    def visit(point, seed, word):
        if len(word) == depth:
            records[point].append((seed, word))
            return
        base = pair.add(cover.marks, pair.act(TAU, point))
        for a, turn in enumerate(tower.TURNS):
            visit(pair.act(turn, base), seed, (a, *word))

    for seed in seeds:
        visit(cover.points(seed), seed, ())
    return records


def matches(rows, tag, phase):
    return {(seed, word) for seed, word in rows
            if (tag is None or word[0] == tag) and (phase is None or sum(word) % 3 == phase)}


def verify_small(cover, seeds, depth):
    rows = flat_fixture(cover, seeds, depth)
    indexed = flat_index(cover, seeds, depth)
    assert rows.keys() == indexed.keys()
    assert all(Counter(rows[q]) == Counter(indexed[q]) for q in rows)
    read = point_reader(cover, 21, depth)
    summary = Counter()
    for point in product(*column_tables(cover)):
        expected = rows.get(point, ())
        for tag, phase in product((None, 0, 1, 2), repeat=2):
            found = read(point, tag, phase)
            assert len(found) == len(set(found))
            assert set(found) == matches(expected, tag, phase)
            summary["observations"] += 1
            summary["misses"] += not found
            summary["ambiguous"] += len(found) > 1
    print("exhaustive", depth, dict(summary), "covered", len(rows), flush=True)
    return indexed


def spread_control(cover, spread, depth):
    seeds = {cover.join(*cover.labels(z)) for z in spread}
    cap = max(z.norm() for z in seeds)
    rows = flat_index(cover, seeds, depth)
    read = point_reader(cover, cap, depth, seeds)
    counts = Counter()
    for point, group in rows.items():
        for tag, phase in {(w[0], sum(w) % 3) for _, w in group}:
            found = read(point, tag, phase)
            assert set(found) == matches(group, tag, phase)
            counts[len(found)] += len(found)
    assert sum(counts.values()) == len(seeds)*3**depth
    assert sum(counts.values()) - counts[1] == 6615
    print("spread", depth, "cap", cap, "histories by multiplicity", dict(counts))
    return cap


def lift_counts(cover, cap, depth):
    """Number of paths to visit before testing the phase or the seed."""
    lifts = lift_reader(cover, cap, depth)
    pairs = product(range(cover.pair.curve.order), range(cover.pair.companion.order))
    counts = Counter(sum(1 for _ in lifts(i, j, t)) for i, j in pairs for t in range(3))
    assert sum(counts.values()) == 3*cover.modulus
    mean = sum(n*count for n, count in counts.items()) / sum(counts.values())
    print("cap", cap, "depth", depth, "lifts / tagged endpoint", round(mean, 4),
          "min", min(counts), "max", max(counts))


def witness(cover):
    point = ((44, 5), (90, 27))
    labels = tuple(col[q] for col, q in zip(column_tables(cover), point))
    read = history_reader(cover, 21, 5)
    assert read(*labels, 1, 1) == [(Eis(-5, -4), (1, 0, 1, 0, 2))]
    print("witness", labels, "center", cover.join(*labels))
    for z in lift_reader(cover, 21, 5)(*labels, None):
        print("lift", z, list(split_lift(z, 5, 21, None)))


def benchmark(function, repeats=5):
    timings = []
    for _ in range(repeats):
        start = perf_counter()
        function()
        timings.append(perf_counter()-start)
    return median(timings)


def timing(cover, cap, depth, seeds, flat=None):
    rng = Random(235 + depth)
    read = point_reader(cover, cap, depth)
    setup = benchmark(lambda: point_reader(cover, cap, depth))
    generated, uniform, labelled = [], [], []
    direct = history_reader(cover, cap, depth)
    for _ in range(512):
        word = tuple(rng.choices(range(3), k=depth))
        seed = rng.choice(seeds)
        offset, linear = tower.compose(word)
        point = cover.points(offset+linear*seed)
        query = point, word[0], sum(word) % 3
        assert read(*query) == [(seed, word)]
        generated.append(query)
        labelled.append((*cover.labels(offset+linear*seed), *query[1:]))
        uniform.append((cover.points(Eis(rng.randrange(cover.modulus))),
                        rng.randrange(3), rng.randrange(3)))
    for point, tag, phase in uniform:
        for seed, word in read(point, tag, phase):
            offset, linear = tower.compose(word)
            assert cover.points(offset+linear*seed) == point
            assert word[0] == tag and sum(word) % 3 == phase

    def per_query(batch, fn):
        return benchmark(lambda: [fn(*args) for args in batch]) / len(batch)

    lookups = [per_query(batch, read) for batch in (generated, uniform)]
    radius_ratio = (radius_squared(cap, depth)/cover.modulus)**0.5
    assert 16*radius_squared(cap, depth) < 27*cover.modulus
    print("radius / sqrt(M)", round(radius_ratio, 4),
          "labelled us", round(per_query(labelled, direct)*1e6, 2))
    print("M", cover.modulus, "depth", depth, "entries", cover.pair.curve.order + cover.pair.companion.order,
          "histories", len(seeds)*3**depth, "setup ms", round(setup*1000, 3),
          "generated / uniform us", [round(s*1e6, 2) for s in lookups], flush=True)
    if flat is not None:
        build = benchmark(lambda: flat_index(cover, seeds, depth))
        query_time = per_query(generated, lambda q, a, b: matches(flat.get(q, ()), a, b))
        print("flat setup ms", round(1000*build, 3), "generated us", round(1e6*query_time, 3),
              "break-even queries", round((build-setup)/(lookups[0]-query_time)))


def main():
    small = SeededWalk(3).cover
    disk, spread = observations.families(small)
    assert disk == set(compact_disk(21))
    for depth in (4, 5):
        flat = verify_small(small, disk, depth)
        timing(small, 21, depth, sorted(disk, key=lambda z: (z.a, z.b)), flat)
    witness(small)
    for depth in range(4, 8):
        lift_counts(small, 21, depth)
    lift_counts(small, spread_control(small, spread, 5), 5)
    large = EisensteinCover.from_primes(1483, 1447)
    for depth in (7, 8):
        timing(large, 360, depth, compact_disk(360))


if __name__ == "__main__":
    main()
