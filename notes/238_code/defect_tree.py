"""Breadth-first defect measurements on the four fixed toy pairs, with affine inputs only."""
import csv
from pathlib import Path
from collections import Counter
from functools import lru_cache
from .compare import orbit, orbit_key
from .matched import PAIRS, matched_cover
from .transfer_laws import subtract
from draft.cm_transfer import CMTransfer


def observations(C, reverse=False):
    codec = CMTransfer(C.pair, reverse=reverse)
    E, F = codec.source, codec.target
    A = C.marks[int(reverse)]

    @lru_cache(maxsize=4096)
    def T(P):
        return codec.encode(P)[0]

    def edges(P):
        U = T(P)
        for op, R in (('double', P), ('increment', A)):
            child = E.add(P, R)
            D = subtract(F, T(child), F.add(U, T(R)))
            yield op, child, D
    return E, F, A, edges


def label_tree(C, limit):
    E, F, A, edges = observations(C)
    frontier, visited = [A], {A}
    first = {'double': {}, 'increment': {}, 'either': {}}
    origins, witnesses = {}, {}
    depth = 0
    while frontier and depth < limit:
        depth += 1
        following = []
        for P in frontier:
            for op, child, D in edges(P):
                key = orbit_key(F, D)
                first[op].setdefault(key, depth)
                first['either'].setdefault(key, depth)
                if child not in visited:
                    visited.add(child)
                    following.append(child)
                # Can a current defect alone predict the next doubling defect?
                if op not in witnesses:
                    if (op, key) in origins:
                        parent, prev = origins[op, key]
                        d0 = next(edges(prev))[2]
                        d1 = next(edges(child))[2]
                        if orbit_key(F, d0) != orbit_key(F, d1):
                            witnesses[op] = (parent, P, key, orbit_key(F, d0), orbit_key(F, d1))
                    else:
                        origins[op, key] = P, child
        frontier = following
    full = not frontier
    if full:
        assert len(visited) == E.order
    print('  labels: depth, complete, reached sources, target classes',
          depth, full, len(visited), 1+(F.order-1)//6)
    for op, seen in first.items():
        freq = Counter(seen.values())
        print(' ', op, 'total', len(seen), 'by first depth',
              [freq[i] for i in range(1, max(freq)+1)])
    print('  divergent successors (parents, key, next keys)', witnesses)
    return first


def recursive(C, limit):
    # Different experiment: the defect itself becomes the next affine input.
    sides = [observations(C, reverse) for reverse in (False, True)]
    A = C.marks[0]
    frontier, visited = [A], [{A}, set()]
    seen = [{orbit_key(sides[0][0], A)}, set()]
    counts = []
    for depth in range(1, limit+1):
        _, F, _, edges = sides[(depth-1) % 2]
        side = depth % 2
        following = []
        before = len(seen[side])
        for X in frontier:
            for _, _, D in edges(X):
                if D not in visited[side]:
                    visited[side].add(D)
                    following.append(D)
                    seen[side].add(orbit_key(F, D))
        counts.append(len(seen[side])-before)
        frontier = following
        if not frontier:
            break
    print('  recursive: new classes at each depth (odd companion, even source)', counts)


def folded(C, recurse=False):
    """Use the full signed CM orbit before each move, at no depth cost."""
    sides = [observations(C, reverse) for reverse in (False, True)]
    A = C.marks[0]
    frontier = [A]
    visited = [{orbit_key(sides[0][0], A)}, set()]
    first = {}
    depth = 0
    while frontier:
        side = depth % 2 if recurse else 0
        E, F, _, edges = sides[side]
        depth += 1
        following = []
        for X in frontier:
            double_keys = set()
            for P in sorted(orbit(E, X)):
                for op, child, D in edges(P):
                    key = orbit_key(F, D)
                    if op == 'double':
                        double_keys.add(key)
                    first.setdefault((side, op, key), depth)
                    next_side, dest = (1-side, D) if recurse else (side, child)
                    node = orbit_key(sides[next_side][0], dest)
                    if node not in visited[next_side]:
                        visited[next_side].add(node)
                        following.append(dest)
            assert len(double_keys) == 1
        frontier = following
    print('  folded', 'recursive' if recurse else 'source', 'visited', list(map(len, visited)))
    for side in range(2 if recurse else 1):
        for op in ('double', 'increment'):
            freq = Counter(d for (s, branch, _), d in first.items() if s == side and branch == op)
            print(' ', side, op, sum(freq.values()), sorted(freq.items()))
    return first


def export(C, original):
    free = folded(C)
    rec = folded(C, True)
    F = C.pair.companion
    keys = set(original['either'])
    assert keys == {k for _, _, k in free}
    path = Path(__file__).with_name('defect_depths_192.csv')
    with path.open('w', newline='') as f:
        writer = csv.writer(f, lineterminator=chr(10))
        writer.writerow(['x_cubed', 'double', 'increment', 'free_double', 'free_increment',
                         'recursive_free_double', 'recursive_free_increment'])
        for key in sorted(keys, key=lambda v: -1 if v is None else v):
            row = ['O' if key is None else key]
            for op in ('double', 'increment'):
                if key in original[op]:
                    assert free[0, op, key] <= original[op][key]
                row.append(original[op].get(key))
            for tree in (free, rec):
                row.extend(tree.get((0, op, key)) for op in ('double', 'increment'))
            writer.writerow(row)


def controls(C):
    E, F, A, edges = observations(C)
    first = list(edges(A))
    assert first[0][1:] == first[1][1:]
    assert list(edges(E.mul(-1, A)))[1][2] is None
    assert first[1][2] is not None
    print('  first D', first[0][2], 'key', orbit_key(F, first[0][2]))
    for P in (A, E.add(A, A), E.phi(A)):
        (_, X, d), (_, Y, i) = edges(P)
        (_, _, next_d), _ = edges(Y)
        _, (_, Z, inc1) = edges(X)
        _, (_, _, inc2) = edges(Z)
        assert F.add(F.add(i, i), next_d) == F.add(d, F.add(inc1, inc2))


if __name__ == '__main__':
    for name in PAIRS:
        C = matched_cover(name)
        print(name)
        controls(C)
        first = label_tree(C, 40 if name == 'secp192k1' else 16)
        if name == 'secp192k1':
            export(C, first)
        recursive(C, 12)
