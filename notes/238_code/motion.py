"""Forward marker histories on the two fixed toy pairs. Run with -m notes.238_code.motion."""
from collections import Counter

from draft import Eis
from .landscape import fixtures, readings


def transitions(cover, side, order):
    """Check local tick permutations against actual point operations, including O."""
    curve = (cover.pair.curve, cover.pair.companion)[side]
    mark = cover.marks[side]
    points = [cover.points(Eis(i))[side] for i in range(order)]
    assert len(set(points)) == order
    indices = range(order)
    double = [2*i % order for i in indices]
    half = [pow(2, -1, order)*i % order for i in indices]
    inc = [(i+1) % order for i in indices]
    dec = [(i-1) % order for i in indices]
    for i, point in enumerate(points):
        assert curve.add(point, point) == points[double[i]]
        assert curve.add(point, mark) == points[inc[i]]
        assert double[half[i]] == inc[dec[i]] == i
        assert double[inc[i]] == inc[inc[double[i]]]
        assert half[inc[inc[i]]] == inc[half[i]]
    return [readings(P, curve.p) for P in points], (double, half, inc, dec)


def histories(rows, permutation, mask):
    """At depth d label starts by their ordered readings at times 0 through d."""
    labels = [tuple(v for j, v in enumerate(row) if mask >> j & 1) for row in rows]
    while True:
        yield labels
        # A prefix and its one-step shift jointly determine the extended word.
        ids = {}
        refined = [ids.setdefault((label, labels[permutation[i]]), len(ids))
                   for i, label in enumerate(labels)]
        if len(ids) == len(set(labels)):
            return  # No class split. The next class is determined everywhere.
        labels = refined


def widths(labels):
    counts = Counter(labels)
    return [counts[v] for v in labels]


def experiment(p, q, cover):
    cols = [transitions(cover, side, order) for side, order in enumerate((q, p))]
    print(f'Fields p={p}, q={q}. Reference 14. Counts include time zero.')
    names = ('minus', 'plus', 'both x characters', 'y', 'minus and y',
             'plus and y', 'all three')
    for mask, name in enumerate(names, 1):
        print(name)
        walks = [[list(histories(rows, move, mask)) for move in moves]
                 for rows, moves in cols]
        for local in walks:
            for forward, reverse in [(local[0], local[1]), (local[2], local[3])]:
                assert len(forward) == len(reverse)
                for first, last in zip(forward, reverse):
                    assert sorted(Counter(first).values()) == sorted(Counter(last).values())
            if mask == 3:
                for direction in local[:2]:
                    final = direction[-1]
                    assert all(final[i] == final[-i] for i in range(len(final)))
            if mask == 4:
                assert len(local[0]) == len(local[1]) == 1
        for op, label in enumerate(('double', 'half', '+G', '-G')):
            paths = [col[op] for col in walks]
            trace = []
            # Independent check using explicit ordered words for every paired start.
            move_a, move_b = [moves[op] for _, moves in cols]
            step = [cover.scalar_tick(move_a[k % q], move_b[k % p]) for k in range(p*q)]
            assert sorted(step) == list(range(p*q))
            positions = list(range(p*q))
            words = [()] * (p*q)
            initial = [(paths[0][0][k % q], paths[1][0][k % p]) for k in positions]
            for depth in range(max(map(len, paths))):
                a, b = [path[min(depth, len(path)-1)] for path in paths]
                words = [word + (initial[i],) for word, i in zip(words, positions)]
                positions = [step[i] for i in positions]
                groups = Counter(words)
                wa, wb = widths(a), widths(b)
                assert all(groups[word] == wa[k % q]*wb[k % p] for k, word in enumerate(words))
                trace.append(f'{wa[14 % q]}x{wb[14 % p]}={groups[words[14]]}')
            if mask == 3 and op < 2:
                assert all(wa[i] == (1 if i == 0 else 2) for i in range(q))
                assert all(wb[j] == (1 if j == 0 else 2) for j in range(p))
            if op >= 2:
                assert len(groups) == p*q
            print(f'  {label:6} {" -> ".join(trace)}  '
                  f'classes={len(groups)} largest={max(groups.values())} '
                  f'unique={sum(n == 1 for n in groups.values())}')


if __name__ == '__main__':
    for fixture in fixtures():
        experiment(*fixture)
