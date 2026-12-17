"""Count histories of the fixed AUTOS toy walk under different observations."""
from collections import Counter, defaultdict
from importlib import import_module
from itertools import product
from math import log
from pathlib import Path
from random import Random
import sys
from typing import NamedTuple

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from draft import Eis, SeededWalk
from draft.eisenstein import ONE, TAU, UNITS, W

tower = import_module("notes.232_code.frame_tower")
projected = import_module("notes.226_code.projected")


class History(NamedTuple):
    seed: Eis
    word: tuple
    endpoint: tuple
    tag: tuple
    delta: tuple
    trace: tuple


def entropy(counts):
    """Shannon entropy in trits, for positive cell counts."""
    size = sum(counts)
    return sum(n * log(size/n, 3) for n in counts) / size


def families(cover):
    disk = {Eis(a, b) for a, b in product(range(-6, 7), repeat=2)
            if 0 < Eis(a, b).norm() <= 21}
    spread = {}
    for i in Random(234).sample(range(1, cover.modulus), cover.modulus-1):
        z = Eis(i)
        if 0 in cover.labels(z) or cover.labels(z) in spread:
            continue
        for unit in UNITS:
            spread[cover.labels(unit*z)] = unit*z
        if len(spread) == len(disk):
            break
    assert len({cover.labels(z) for z in disk}) == len(disk) == len(spread) == 84
    return disk, set(spread.values())


def readings(cover):
    # Note 226 computes the full base traces by taking Frobenius sums.
    traces = []
    for model, mark in zip(((79, 3), (97, 5)), cover.marks):
        _, values = projected.inspect(projected.direct(*model), mark)
        traces.append(values)
    return traces


def observations(cover, seeds, depth, traces):
    """Enumerate forward, using the two point permutations as lossless labels."""
    curves = cover.pair.curve, cover.pair.companion
    columns = [[curve.mul(k, mark) for k in range(curve.order)]
               for curve, mark in zip(curves, cover.marks)]
    assert all(len(set(col)) == len(col) for col in columns)
    rows = []
    for word in product(range(3), repeat=depth):
        offset, linear = tower.compose(word)
        # The synchronized start is shifted by G. Its output differs by linear*G.
        delta = cover.labels(linear)
        shift = tuple(col[i] for col, i in zip(columns, delta))
        shift_trace = tuple(table[i] for table, i in zip(traces, delta))
        # Note 233: a B swap before the last fold is equivalent to retaining
        # the ordinary endpoint and the rotated B mark.
        tag = cover.points(W**word[0])[1]
        for seed in seeds:
            i, j = cover.labels(offset + linear*seed)
            q = columns[0][i], columns[1][j]
            rows.append(History(seed, word, q, tag, shift, shift_trace))
    return rows


def report(rows, name, key):
    by_reading = defaultdict(list)
    for row in rows:
        by_reading[key(row)].append(row)
    n = len(rows)
    resolved = Counter()
    remaining = Counter()
    for group in by_reading.values():
        for label, counts in (("start", Counter(r.seed for r in group)),
                              ("word", Counter(r.word for r in group))):
            remaining[label] += len(group) * entropy(counts.values())
            if len(counts) == 1:
                resolved[label] += len(group)
        if len({row.word[0] for row in group}) == 1:
            resolved["outer"] += len(group)
        if len(group) == 1:
            resolved["history"] += 1
    print(name, "distinct readings", len(by_reading),
          "mean remaining trits (word, start)", *(round(remaining[k]/n, 6) for k in ("word","start")),
          "exact counts (outer, word, start, history)", *(resolved[k] for k in ("outer","word","start","history")))
    return by_reading


def witness(cover, histories):
    """Replay the two starts directly, independently of the block formula."""
    def step(x, a):
        base = cover.pair.add(cover.marks, cover.pair.act(TAU, x))
        return cover.pair.act(W**a, base)

    for row in histories:
        point = cover.points(row.seed)
        shifted = cover.pair.add(point, cover.marks)
        for a in reversed(row.word):
            point, shifted = step(point, a), step(shifted, a)
        assert point == row.endpoint and shifted == cover.pair.add(point, row.delta)
        print("witness", row)


def experiment(cover, traces, name, seeds, depth):
    rows = observations(cover, seeds, depth, traces)
    print(name, "depth", depth, "starts", len(seeds), "histories", len(rows))
    first = report(rows, "A", lambda r: r.endpoint[0])
    paired = report(rows, "A+B", lambda r: r.endpoint)
    print("histories per paired point", sorted(Counter(map(len, paired.values())).items()))
    tagged = report(rows, "A+B and last swap", lambda r: (r.endpoint, r.tag))
    synced = report(rows, "A+B and displacement", lambda r: (r.endpoint, r.delta))
    both = report(rows, "A+B and both", lambda r: (r.endpoint, r.tag, r.delta))
    # In these fixtures either base trace of the displacement reads its whole phase.
    for i in (0, 1):
        assert len({r.trace[i] for r in rows}) == len({r.delta for r in rows}) == 3
    assert len({tuple(p[1] for p in r.delta) for r in rows}) == 1
    if name == "uniform":
        assert len(paired) == cover.modulus
        assert all(len(group) == 3**depth for group in paired.values())
    if name == "compact" and depth == 4:
        assert all(len({r.word[:-1] for r in group}) == 1 for group in paired.values())
        assert len(tagged) == len(paired) and len(synced) == len(rows)
        sample = paired[cover.points(tower.compose((1, 2, 0))[0] + TAU**3*(ONE + TAU))]
        expected = (ONE, -2 - 2*W, W-1)
        assert {(r.seed, r.word) for r in sample} == {(s, (1, 2, 0, d)) for d, s in enumerate(expected)}
        assert all(tower.act(r.word[-1], r.seed) == ONE + TAU for r in sample)
        witness(cover, sample)
    if name == "compact" and depth == 5:
        assert len(both) == len(rows)
        offset, linear = tower.compose((1, 0, 1, 0, 2))
        sample = paired[cover.points(offset + linear * Eis(-5, -4))]
        assert len(sample) == 4
        assert len({r.word[0] for r in sample}) == 2
        assert sorted(Counter(r.delta for r in sample).values()) == [1, 1, 2]
        target = next(r for r in sample if r.seed == Eis(-5, -4))
        column = first[target.endpoint[0]]
        print("A witness histories, words, seeds", len(column), len({r.word for r in column}),
              len({r.seed for r in column}))
        assert len(synced[target.endpoint, target.delta]) == 2
        assert len(tagged[target.endpoint, target.tag]) == 3
        assert both[target.endpoint, target.tag, target.delta] == [target]
        witness(cover, sample)


if __name__ == "__main__":
    cover = SeededWalk(3).cover
    traces = readings(cover)
    disk, spread = families(cover)
    experiment(cover, traces, "known", [Eis(14)], 4)
    experiment(cover, traces, "uniform", [Eis(i) for i in range(cover.modulus)], 2)
    for depth in (4, 5):
        experiment(cover, traces, "compact", disk, depth)
        experiment(cover, traces, "spread", spread, depth)
