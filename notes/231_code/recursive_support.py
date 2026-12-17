"""Finite carry certificate and exhaustive counts on the three Note 77 fixtures."""
from collections import Counter, deque
from functools import cache
from importlib import import_module
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from draft import Curve, Frame, ScalarField
from draft.eisenstein import TAU, UNITS, ZERO
from draft.scalar import cf_address

trial = import_module("notes.77_code.two_level_trial")
DIGITS = trial.DIGITS
HEX = (ZERO, *UNITS)
START = frozenset({ZERO})


@cache
def successors(carries, digit):
    outputs = set()
    for carry in carries:
        for z in HEX:
            value = carry + z - digit
            if (value.a + value.b) % 3 == 0:
                quotient = value / TAU
                assert TAU * quotient == value
                outputs.add(quotient)
    return frozenset(outputs)


def certificate():
    pending = deque([START])
    seen = {START}
    while pending:
        state = pending.popleft()
        for digit in DIGITS:
            child = successors(state, digit)
            if child not in seen:
                seen.add(child)
                pending.append(child)
    counts = Counter(map(len, seen))
    assert counts == {1: 1, 3: 2, 4: 6, 5: 18, 6: 24, 7: 3}
    assert all(ZERO in state for state in seen)
    print("Reachable carry sets by size", sorted(counts.items()))

    # Count each normalized word once, independently check against actual sets.
    states = Counter({START: 1})
    block = {ZERO}
    for depth in range(21):
        size = sum(len(state) * k for state, k in states.items())
        assert sum(states.values()) == 3**depth
        if depth <= 7:
            assert size == len(block)
        if depth in (1, 2, 4, 7, 12, 20):
            print("depth", depth, "hex support / ternary words", size / 3**depth)
        if depth < 7:
            block = {TAU * a + z for a in block for z in HEX}
        updated = Counter()
        for state, k in states.items():
            for digit in DIGITS:
                updated[successors(state, digit)] += k
        states = updated


def fixture(prime):
    curve = Curve.j0(prime, 3)
    points = [None]
    for _ in range(curve.order - 1):
        points.append(curve.add(points[-1], trial.G))
    assert len(set(points)) == curve.order and curve.add(points[-1], trial.G) is None
    offsets = [curve.mul(d % curve.order, trial.G) for d in DIGITS]
    moves = {q: tuple(curve.add(curve.tau(q), d) for d in offsets) for q in points}
    for i in range(3):
        assert len({row[i] for row in moves.values()}) == curve.order
    return curve, points, moves


def partitions(curve, points):
    field = ScalarField.from_curve(curve)
    labels = {name: {} for name in ("sign", "sextic", "CF1", "CF2", "CF3", "projected-x-3")}
    for q in points:
        word = Frame.from_xy(curve, q).address() if q else []
        for length in (1, 2, 3):
            labels[f"CF{length}"][q] = tuple(word[:length]) if q else None
        labels["sign"][q] = q[0] if q else None
        labels["sextic"][q] = trial.orbit(curve, q)[0]
        projected = cf_address(field, curve.scalar_ev(curve.lift(q[0]))) if q else ()
        labels["projected-x-3"][q] = projected[3] if len(projected) > 3 else None
    return labels


def forward_counts(curve, seeds, depth):
    # Independent labelled oracle. Generate each word by its polynomial on the scalar line.
    n = curve.order
    t = curve.scalar_ev(TAU)
    offsets = [0]
    for _ in range(depth):
        offsets = [(d + t * a) % n for a in offsets for d in DIGITS]
    indices = Counter((offset + pow(t, depth, n) * s) % n for s in seeds for offset in offsets)
    return Counter({curve.mul(k, trial.G): count for k, count in indices.items()})


def propagate(curve, seeds, moves, labels, levels, name):
    supports = [seeds]
    entries = [len(seeds)]
    setup = [0]
    for _ in range(levels):
        reached = {v for q in supports[-1] for v in moves[q]}
        keys = {labels[v] for v in reached}
        # Check that the two symmetry quotients can be expanded locally.
        if name == "sign":
            expanded = reached
        elif name == "sextic":
            expanded = set()
            for q in keys:
                for _ in range(6):
                    expanded.add(q)
                    q = trial.neg(curve, curve.phi(q)) if q else None
        else:
            expanded = {q for q in moves if labels[q] in keys}
        assert expanded == {q for q in moves if labels[q] in keys}
        setup.append(3 * len(supports[-1]))
        supports.append(expanded)
        entries.append(len(keys))
    return supports, entries, setup


def best_schedule(n, supports, depth):
    """Minimize the total lookups over all n roots, given these support sizes."""
    live = {0: n}
    for remaining, block in enumerate(supports):
        i = depth - remaining
        live[i] = 3**i * len(block)
    best = {0: (0, (0,))}
    for j in sorted(live.keys() - {0}):
        best[j] = min((cost + live[i] * 3**(j-i), path + (j,))
                      for i, (cost, path) in best.items())
    # All schedules are small enough to score independently on the fixtures.
    interior = sorted(live.keys() - {0, depth})
    costs = []
    for length in range(len(interior)+1):
        for subset in combinations(interior, length):
            path = (0, *subset, depth)
            costs.append(sum(live[i] * 3**(j-i) for i, j in zip(path, path[1:])))
    assert best[depth][0] == min(costs)
    return best[depth]


def audit(moves, supports, depth, truth, schedule):
    # Count the recursive probes at *all* possible roots by summing over incoming
    # arcs. Each root has three children. Only accepted children are expanded.
    paths = Counter({q: 1 for q in supports[0]})
    work = Counter()
    for remaining in range(depth):
        checked = depth - remaining in schedule
        active = supports[remaining] if checked else moves.keys()
        assert paths.keys() <= active
        new_paths = Counter()
        new_work = Counter({q: 3 if checked else 0 for q in moves})
        for child in active:
            for parent in moves[child]:
                if paths[child]:
                    new_paths[parent] += paths[child]
                new_work[parent] += work[child]
        work, paths = new_work, new_paths
    assert paths == truth
    # Every retained prefix automatically passes its ancestors.
    widths = {0: len(moves)}
    for i in schedule[1:]:
        widths[i] = 3**i * len(supports[depth-i])
    assert sum(work.values()) == sum(widths[i] * 3**(j-i)
                                     for i, j in zip(schedule, schedule[1:]))
    return work, widths


def check(prime):
    curve, points, moves = fixture(prime)
    n = curve.order
    labels = partitions(curve, points)
    for compact in (True, False):
        reps = trial.seed_orbits(curve, max(1, (isqrt(n) + 3)//6), compact)
        indices = {curve.scalar_ev(u*z) for z in reps for u in trial.POWERS}
        seeds = {curve.mul(k, trial.G) for k in indices}
        depth = 1
        while len(seeds) * 3**depth < n:
            depth += 1
        truth = forward_counts(curve, indices, depth)
        assert sum(truth.values()) == len(seeds) * 3**depth
        print("order", n, "compact" if compact else "spread", "seeds", len(seeds),
              "depth", depth, "covered/n", len(truth)/n, "paths/n", sum(truth.values())/n)
        for name, partition in labels.items():
            supports, entries, setup = propagate(curve, seeds, moves, partition, depth-1, name)
            if name == "sign":
                exact = seeds
                for support in supports:
                    assert support == exact
                    exact = {v for q in exact for v in moves[q]}
                assert exact == truth.keys()
            if name == "sextic":
                assert all(len(block) <= 7 * len(seeds) * 3**j
                           for j, block in enumerate(supports))
            cuts = range(depth) if name in ("sign", "sextic") else [depth-1]
            for cut in cuts:
                schedule = (0, *range(depth-cut, depth+1))
                work, widths = audit(moves, supports, depth, truth, schedule)
                cost, best = best_schedule(n, supports[:cut+1], depth)
                if best != schedule:
                    optimized, _ = audit(moves, supports, depth, truth, best)
                    assert sum(optimized.values()) == cost
                else:
                    assert sum(work.values()) == cost
                if name in ("sign", "sextic"):
                    factor = 2 if name == "sign" else 6
                    assert len(truth) <= factor * entries[cut] * 3**(depth-cut)
                generated = sum(work[q] * k for q, k in truth.items()) / sum(truth.values())
                outside = [work[q] for q in points if q not in truth]
                misses = sum(outside) / len(outside) if outside else None
                print(name, "cut", cut, "entries/n", round(sum(entries[:cut+1])/n, 4),
                      "setup arcs/n", round(sum(setup[:cut+1])/n, 4),
                      "mean lookups", round(sum(work.values())/n, 3),
                      "generated", round(generated, 3), "outside", misses,
                      "live prefixes", [round(widths[i]/n, 3) for i in schedule[1:]],
                      "best levels", best[1:], "best mean", round(cost/n, 3),
                      "best entries/n", round(sum(entries[depth-i] for i in best[1:])/n, 4))


if __name__ == "__main__":
    certificate()
    for p in (127, 1051, 10099):
        check(p)
