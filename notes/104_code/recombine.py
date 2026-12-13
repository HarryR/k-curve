"""Run python3 -m notes.104_code.recombine [--example] from the repository root."""
import argparse
from functools import partial
from importlib import import_module
from itertools import product

import numpy as np

from draft import Curve

motion = import_module("notes.103_code.associative")
planes = import_module("notes.96_code.potential")
ONE = motion.ONE


def signed_pair(E, Q, k):
    """A turn and counterturn with world steps Q,Q."""
    return (Q, ONE, k), (motion.scale(E.p, motion.unit(E, -k), Q), ONE, -k)


def run_step(E, target, k, m):
    """Solve (1 + v + ... + v^(m-1))T = target for a nonclosing partial turn.

    Assume 3 is invertible modulo the group order. For dyadic m > 1
    and order 3 or 6, m mod 6 is 2 or 4. The two-term
    sum is 1+v. The four-term sum is 1 for order 3, or v+v^2 for order 6.
    """
    if m == 1:
        return target
    if m < 1 or k % 3 == 0 or m % 6 not in (2, 4):
        raise ValueError("expected m = 2 or 4 mod 6 and a turn of order 3 or 6")
    if m % 6 == 4:
        if k % 2 == 0:
            return target
        target = motion.scale(E.p, motion.unit(E, -k), target)
    # (1+v)(1+v^-1) = 1 for order 3 and 3 for order 6.
    other = motion.scale(E.p, motion.unit(E, -k), target)
    T = E.add(target, other)
    return E.mul(pow(3, -1, E.order), T) if k % 2 else T


def two_runs(E, P, Q, m, k, j):
    """Two constant-turn runs of length m, constrained to the ordinary midpoint."""
    if (k+j)*m % 6:
        raise ValueError("the reduced frame must return")
    target = E.mul(m, Q)
    first = run_step(E, target, k, m)
    second = run_step(E, target, j, m)  # world coordinates
    local = motion.scale(E.p, motion.unit(E, -k*m), second)
    join = partial(motion.compose, E)
    left = motion.repeat(join, (first, ONE, k), m)
    right = motion.repeat(join, (local, ONE, j), m)
    mid = join((P, ONE, 0), left)
    state = join(mid, right)
    assert mid[0] == E.add(P, target)
    assert state == join((P, ONE, 0), join(left, right))
    assert state[0] == E.add(mid[0], target) and state[2] % 6 == 0
    area = (motion.turning_area(E, P, first, k, m)
            + motion.turning_area(E, mid[0], second, j, m))
    return state, area, (first, second)


def run_vertices(E, P, step, k, m):
    path = [P]
    for i in range(m):
        T = motion.scale(E.p, motion.unit(E, k*i), step)
        path.append(E.add(path[-1], T))
    return path


def direct_area(E, path):
    x = [motion.lift(E, A) for A in path]
    return motion.arc(x)[1] + motion.pair(x[0], x[-1])


def example(E, Q):
    P = E.mul(4, Q)
    k, j = 1, -1
    left, right = signed_pair(E, Q, k)
    pair = motion.compose(E, left, right)
    assert pair == (*motion.advance(E, None, Q, 2), 0)
    print("local steps", left[0], right[0], "pair", pair)
    for m in (1, 2, 4, 8):
        state, area, (T, U) = two_runs(E, P, Q, m, k, j)
        path = run_vertices(E, P, T, k, m)
        path.extend(run_vertices(E, path[-1], U, j, m)[1:])
        straight = run_vertices(E, P, Q, 0, 2*m)
        assert straight[::m] == path[::m]
        assert np.array_equal(direct_area(E, path), area)
        actual = direct_area(E, straight)
        if m == 2:
            print("straight", straight, "turns", path)
            f = motion.advance(E, P, Q, 2*m)[1]
            print("chord readings", motion.readings(E.p, f), motion.readings(E.p, state[1]))
            assert f != state[1] and not np.array_equal(actual, area)
            x = [motion.lift(E, A) for A in straight]
            left, right = motion.arc(x[:m+1]), motion.arc(x[m:])
            cross = motion.pair(left[0], right[0])
            _, correction = motion.join_arcs(left, right)
            assert np.array_equal(correction + motion.pair(x[0], x[-1]), actual)
            print("corrections", left[1].tolist(), right[1].tolist(),
                  "cross", cross.tolist(), "combined", correction.tolist())
        if m == 1:
            assert straight == path and np.array_equal(actual, area)
        print("half", m, "first steps", T, U, "ordinary", actual.tolist(), "turns", area.tolist())


def turn_profile(x, v, m):
    """Index by [displacement, start, plane]. Return area and drift per 6N steps."""
    n = len(x)
    a = sum(pow(v, i, n) for i in range(m % 6)) % n
    t = np.arange(n)[:, None]*pow(a, -1, n) % n
    starts = np.broadcast_to(np.arange(n), (n, n))
    index = starts
    prefix = [np.zeros((n, n, 6), dtype=np.int64)]
    for _ in range(6):
        nxt = (index+t) % n
        prefix.append(prefix[-1]+planes.wedge(x[index], x[nxt]))
        index, t = nxt, v*t % n
    assert np.array_equal(index, starts)
    b, r = divmod(m, 6)
    return b*prefix[6] + prefix[r], n*prefix[6]


def straight_profile(x, m):
    """All starts for 2m ordinary steps. Increasing m by 6N adds 12 circuits."""
    n = len(x)
    edge = planes.wedge(x, np.roll(x, -1, axis=0))
    b, r = divmod(2*m, n)
    total = edge.sum(axis=0)
    value = np.tile(b*total, (n, 1))
    for i in range(r):
        value += np.roll(edge, -i, axis=0)
    return value, 12*total


def possible_rows(offset, drift):
    """Find a nonnegative integer root per row, choosing 0 for identically zero rows."""
    i = np.arange(len(offset))
    j = np.argmax(np.abs(drift), axis=1)
    slope = drift[i, j]
    h = -offset[i, j] // np.where(slope == 0, 1, slope)
    h[slope == 0] = 0
    match = (h >= 0) & np.all(offset+h[:, None]*drift == 0, axis=1)
    return [(int(r), int(h[r])) for r in i[match]]


def check_reuse(x, residues, unit):
    """Can an action on the first path-minus-chord give the second one?"""
    n = len(x)
    edge = planes.wedge(x, np.roll(x, -1, axis=0))
    W = edge.sum(axis=0)
    # One tick takes (a+b*w,c+d*w) to (-b+(a-b)*w,-c-d*w).
    tick = np.array([[0, 1, 0, 0], [-1, -1, 0, 0],
                     [0, 0, -1, 0], [0, 0, 0, -1]])
    assert np.array_equal(x @ tick, x[unit*np.arange(n) % n])
    action = planes.plane_map(tick)
    assert np.array_equal(np.linalg.matrix_power(action, 3), np.diag(planes.J))
    # For m = r + hN the corrections are B_r + hW on both sides.
    S = np.zeros_like(edge)
    tested = 0
    for r in range(1, n):
        S += np.roll(edge, 1-r, axis=0)
        if r not in residues:
            continue
        B = S - planes.wedge(x, np.roll(x, -r, axis=0))
        if r in (1, n-1):
            assert np.all(B == (0 if r == 1 else W))
            continue
        right = np.roll(B, -r, axis=0)
        center = n-r
        assert np.array_equal(right[center], -planes.J*B[center])
        assert np.array_equal(W, -planes.J*W)
        for k, sign in product(range(6), (1, -1)):
            M = sign*np.linalg.matrix_power(action, k)
            hits = possible_rows(B @ M-right, np.tile(W @ M-W, (n, 1)))
            assert all(i == center for i, _ in hits)

        # Any Hamilton orthogonal map preserves the unordered pair of squared
        # norms of the self-dual and anti-self-dual triples. First compare sums.
        F, G, w = (v @ planes.PAIR for v in (B, right, W))
        c = ((F-G)*(F+G)).sum(axis=1)
        d = 2*((F-G) @ w)
        for i, h in possible_rows(c[:, None], d[:, None]):
            if i == center:
                continue
            assert d[i] != 0  # hence a unique candidate h

            def norms(v):
                return sorted((v[:3] @ v[:3], v[3:] @ v[3:]))

            assert norms(F[i]+h*w) != norms(G[i]+h*w)
        tested += 1
    print("half reuse", tested, "residues with only the identity midpoint",
          "and two adjacent residues with constant correction")
    assert tested == 46


def check_profiles(E, pts, m, level, pairs, runs, straight, rise):
    """Cross-check the index arithmetic against actual curve commands."""
    n = len(pts)
    length = 2**level
    h, residue = divmod(length, 6*n)
    assert residue == m
    i = (m+4) % n
    P, Q = pts[i], pts[1]
    for k, j in pairs:
        left, a = runs[k]
        right, b = runs[j]
        # Sample both the exact midpoint and a free choice beyond one period.
        t = m % n
        s = (i+t) % n
        _, actual, _ = two_runs(E, P, Q, length, k, j)
        base = left[t, i]+right[t, s]
        drift = a[t, i]+b[t, s]
        expected = base+h*drift.astype(object)
        assert np.array_equal(2*actual, expected @ planes.PAIR)
        d = (m+k) % n
        step = run_step(E, pts[d], k, m)
        actual = motion.turning_area(E, P, step, k, m+6*n)
        assert np.array_equal(2*actual, (left[d, i]+a[d, i]) @ planes.PAIR)
    if m in (2, 4, 8):
        path = run_vertices(E, P, Q, 0, 2*(m+6*n))
        assert np.array_equal(2*direct_area(E, path), (straight[i]+rise) @ planes.PAIR)


def sweep(E, Q):
    pts = planes.area.cycle(E, Q)
    n = len(pts)
    x = np.stack([planes.point_vector(E, P) for P in pts])
    units = {k: pts.index(motion.scale(E.p, motion.unit(E, k), Q)) for k in (1, -1, 2, -2)}
    pairs = [(k, j) for k, j in product(units, repeat=2) if (k+j) % 3 == 0]
    m, seen, matches = 2, set(), []
    d, start = np.ogrid[:n, :n]
    while m not in seen:
        seen.add(m)
        straight, rise = straight_profile(x, m)
        runs = {k: turn_profile(x, v, m) for k, v in units.items()}
        check_profiles(E, pts, m, len(seen), pairs, runs, straight, rise)
        second = (2*m-d) % n, (start+d) % n
        for k, j in pairs:
            left, a = runs[k]
            right, b = runs[j]
            offset = straight-left-right[second]
            drift = rise-a-b[second]
            for row, h in possible_rows(offset.reshape(-1, 6), drift.reshape(-1, 6)):
                mid, initial = divmod(row, n)
                matches.append((m, k, j, mid, initial, h))
        m = 2*m % (6*n)
    print("classes", len(seen), "pairs", len(pairs), "starts", n,
          "cases", len(seen)*len(pairs)*n*n, "matches", len(matches))
    assert m == 2 and len(seen) == 48 and len(pairs) == 8 and not matches
    check_reuse(x, {m % n for m in seen}, units[1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true", help="skip the whole-cycle checks")
    args = parser.parse_args()
    curve, step = Curve.j0(79, 3), (25, 67)
    example(curve, step)
    if not args.example:
        sweep(curve, step)
