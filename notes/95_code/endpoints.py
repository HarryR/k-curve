"""Endpoint information in quaternion edge sums. Run python3 -m notes.95_code.endpoints."""
from collections import Counter
from importlib import import_module

import numpy as np
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

from draft import Curve, Hurwitz

vol = import_module("notes.93_code.volume")
area = vol.area


def lift(E, pts):
    return vol.coords([Hurwitz.from_eis_coords(u, v) for u, v in area.samples(E, pts)])


def path(E, P, T, length):
    points = [P]
    for _ in range(length):
        points.append(E.add(points[-1], T))
    return points


def known_length(E, P, R, length):
    """Only the two signed endpoints and the constant-step schedule enter."""
    diff = E.add(R, E.mul(-1, P))
    exponent = E.group_structure()[1]
    return E.mul(pow(length, -1, exponent), diff)


def known_three(E, pts, k):
    n = len(pts)
    recovered = np.empty((n, n), dtype=int)
    index = {P: i for i, P in enumerate(pts)}
    for P in pts:
        for R in pts:
            T = known_length(E, P, R, 3)
            assert E.add(P, E.mul(3, T)) == R
            recovered[index[P], index[R]] = index[T]
    # The identity is allowed as a step above. Compare moving paths separately.
    t = np.arange(1, n)[:, None]
    p = np.arange(n)
    total = sum(k[t-1, (p+j*t) % n] for j in range(3))
    r = (p+3*t) % n
    mid = (p+r)*pow(2, -1, n) % n
    half = recovered[p, r]*pow(2, -1, n) % n
    idx = (mid[..., None] + half[..., None]*[-3, -1, 1, 3]) % n
    assert np.array_equal(vol.signature(lift(E, pts)[idx]), total)
    print("three steps, recovered", n*n, "including stationary paths")


def composite_control():
    E = Curve.toy(13, 4)
    pts = [None] + E.all_points()
    fibers = Counter(E.mul(3, T) for T in pts)
    counts = Counter(fibers[D] for D in pts)
    assert counts == {0: 14, 3: 7}
    P, R = (2, 5), (6, 5)
    readings = set()
    for T in pts:
        if E.add(P, E.mul(3, T)) == R:
            total = vol.signature(lift(E, path(E, P, T, 3)))
            readings.add(tuple(total))
            print("order 21 step", T, "doubled sum", total)
    assert len(readings) == 3


def rank_lower_bound(blocks):
    """Row reduction over F_1009 certifies lower bounds on ranks over Q."""
    rows = blocks.reshape(-1, blocks.shape[-2], 6) % 1009
    rank = np.zeros(len(rows), dtype=int)
    inverse = np.array([0] + [pow(j, -1, 1009) for j in range(1, 1009)])
    for col in range(6):
        nz = rows[:, :, col] != 0
        rank += nz.any(axis=1)
        pivot = rows[np.arange(len(rows)), nz.argmax(axis=1)]
        pivot = pivot * inverse[pivot[:, col], None] % 1009
        # Project all rows along the pivot. This kills the pivot row too.
        rows -= rows[:, :, col, None] * pivot[:, None, :]
        rows %= 1009
    return rank.reshape(blocks.shape[:-2])


def unknown_length(pts, k):
    n = len(pts)
    t = np.arange(1, n)[:, None]
    p = np.arange(n)
    # Axes are displacement, start, duration, component. Use every nonzero
    # duration below n. For each duration t -> duration*t is a permutation.
    correction = np.empty((n-1, n, n-1, 6), dtype=np.int64)
    total = np.zeros_like(k)
    for length in range(1, n):
        total += k[t-1, (p+(length-1)*t) % n]
        d = length*t % n
        correction[d-1, p, length-1] = total-k[d-1, p]
    assert not correction[:, :, 0].any()
    keys = correction.view(np.dtype((np.void, correction.strides[-2])))[..., 0]
    ordered = np.sort(keys, axis=-1)
    assert np.all(ordered[..., 1:] != ordered[..., :-1])
    # The opposite-endpoint upper bound comes from elliptic negation on
    # exterior squares. There are only four mixed u-v coordinates.
    opposite = (2*p + t) % n == 0
    rank = rank_lower_bound(correction)
    assert np.array_equal(rank, np.where(opposite, 4, 6))
    print("distinct sums per pair", n-1, "rank census", Counter(rank.ravel().tolist()))
    for length in (1, 2, 3, 94):
        step = 3*pow(length, -1, n) % n
        print("Q to 4Q", length, pts[step], "doubled correction", correction[2, 1, length-1])
    return correction[2, 1].copy()


def fixed_cycle(k):
    n = k.shape[1]
    edge = k[0]
    W = edge.sum(axis=0)
    # Centered prefix: G(P+Q)-G(P) = n K(P,P+Q)-W, including the wrap.
    prefix = np.vstack([np.zeros(6, dtype=int), np.cumsum(edge, axis=0)])
    G = n*prefix-np.arange(n+1)[:, None]*W
    assert not G[-1].any()
    G = G[:-1]
    p = np.arange(n)
    s = np.zeros_like(edge)
    for m in range(1, 2*n+1):
        s += edge[(p+m-1) % n]
        r = (p+m) % n
        chord = k[m % n-1] if m % n else np.zeros_like(edge)
        delta = s - chord
        assert np.array_equal(n*delta-m*W, G[r]-G[p]-n*chord)
        # The canonical forward arc uses only endpoint prefix readings.
        canonical = prefix[r]-prefix[p]+(r < p)[:, None]*W-chord
        assert np.array_equal(delta, canonical + (m//n)*W)
        # One measured component suffices to recover the signed extra turns.
        assert np.all(delta[:, 0]-canonical[:, 0] == (m//n)*W[0])
        if m in (3, 100):
            print("forward", m, "doubled sum", s[1], "doubled correction", delta[1])
    # A signed walk uses the same potential, even with waits and reversals.
    for start in p:
        i = start
        s = np.zeros(6, dtype=int)
        for step in [1, 0, -1, -1, 1] + [-1]*94:
            if step:
                s += step*edge[(i if step == 1 else i-1) % n]
            i = (i+step) % n
        assert np.array_equal(n*s, G[i]-G[start]-94*W)
    print("doubled period", W)
    assert np.array_equal(W, [-132, -20, 20, -460, 436, 156])
    return prefix[:-1]


def concatenate(k, prefix):
    """Compare joining two canonical arcs with taking the direct arc."""
    n = len(prefix)
    W = k[0].sum(axis=0)
    p = np.arange(n)[:, None]
    r = np.arange(n)
    chord = np.zeros((n, n, 6), dtype=int)
    chord[p, (p+np.arange(1, n)) % n] = k.transpose(1, 0, 2)
    delta = prefix[r]-prefix[p]+(r < p)[..., None]*W-chord
    carries = 0
    for mid in range(n):
        triangle = chord[p, mid]+chord[mid, r]-chord
        joined = delta[p, mid]+delta[mid, r]+triangle
        carry = ((mid-p) % n + (r-mid) % n) // n
        assert np.array_equal(joined-delta, carry[..., None]*W)
        carries += int(carry.sum())
    print("canonical arc triples", n**3, "extra turn", carries)


def lattice(rows):
    return hermite_normal_form(Matrix(rows.reshape(-1, 6).tolist()).T)


def mixed_steps(k, corrections):
    # Each elementary triangle can be walked in either orientation with
    # strides +/-Q and +/-2Q. Compare generated integer lattices.
    triangles = k[0] + np.roll(k[0], -1, axis=0) - k[1]
    all_edges = lattice(k)
    assert lattice(triangles) == lattice(corrections) == all_edges
    assert all_edges.cols == 6 and lattice(k.sum(axis=1)).cols == 4
    print("rank of full-cycle sums", lattice(k.sum(axis=1)).cols)
    print("rank of triangle lattice", all_edges.cols)
    left = k[0, 1]+k[1, 2]
    right = k[1, 1]+k[0, 3]
    assert not np.array_equal(left, right)
    print("two orders of Q and 2Q, doubled", left, right)


if __name__ == "__main__":
    curve = Curve.toy(79, 3)
    points = area.cycle(curve, (25, 67))
    table = area.edge_table(lift(curve, points), True)
    known_three(curve, points, table)
    composite_control()
    example = unknown_length(points, table)
    concatenate(table, fixed_cycle(table))
    mixed_steps(table, example)
