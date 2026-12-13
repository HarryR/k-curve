"""Exact three-edge signed volumes. Run python3 -m notes.93_code.volume."""
from collections import Counter, defaultdict
from importlib import import_module

import numpy as np
from sympy import isprime, primerange, primitive_root

from draft import Curve, Hurwitz
from draft.cell import cell_symmetries
from draft.hurwitz import HURWITZ_UNITS

area = import_module("notes.92_code.area")


def coords(q):
    return np.array([(h.r2, h.i2, h.j2, h.k2) for h in q], dtype=np.int64)


def det(a, b, c, d):
    """Laplace expansion by the first two rows, with batch dimensions."""
    def minors(x, y):
        return [x[..., i]*y[..., j] - x[..., j]*y[..., i]
                for i, j in [(0, 1), (0, 2), (0, 3), (2, 3), (3, 1), (1, 2)]]
    left, right = minors(a, b), minors(c, d)
    return sum(x*y for x, y in zip(left, right[3:] + right[:3]))


def signature(path):
    def accumulate(x):
        return area.edges(x[..., :-1, :], x[..., 1:, :]).sum(axis=-2)
    return np.concatenate([accumulate(path), accumulate(path*[1, -1, -1, -1])], axis=-1)


def volume(pair):
    # Both triples are doubled. The squared length difference is quadrupled.
    diff = (pair**2 * [1, 1, 1, -1, -1, -1]).sum(axis=-1)
    assert np.all(diff % 4 == 0)
    return diff // 4


def actions(q):
    def measure(window):
        x = coords(window)
        v = volume(signature(x))
        assert v == -det(*x)
        return v
    v = measure(q)
    assert v == -336 and measure([x.conj() for x in q]) == -v
    for l in HURWITZ_UNITS:
        for r in HURWITZ_UNITS:
            assert measure([l*x*r for x in q]) == v
    counts = Counter()
    for g in cell_symmetries():
        sign = int(det(*np.array(g.columns)))
        assert measure(list(map(g, q))) == sign*v
        counts[sign] += 1
    assert counts == {1: 576, -1: 576}
    print("24-cell determinants", counts)


def classify(pair, v, through_O):
    owners = defaultdict(set)
    keys = []
    for t, row in enumerate(pair.tolist(), 1):
        for vector in row:
            key = area.ray(vector)
            owners[key].add(t)
            keys.append(key)
    ambiguous = np.array([k is None or len(owners[k]) > 1 for k in keys]).reshape(v.shape)
    return Counter(total=v.size, zero=int((v == 0).sum()),
                   ambiguous_O=int((ambiguous & through_O).sum()),
                   ambiguous_zero=int((ambiguous & (v == 0)).sum()),
                   ambiguous_nonzero=int((ambiguous & (v != 0)).sum()))


def step_addition(x, v):
    """Check all T,S at the marked start P=Q, including the zero step."""
    n = len(x)
    t = np.arange(n)
    path = x[(1 + t[:, None]*np.arange(4)) % n]
    j = (t[:, None] + t) % n
    base = path[:, None]
    delta = path[j] - base
    correction = np.zeros_like(j)
    for mask in range(1, 8):
        rows = [base[..., 0, :]]
        for k in range(1, 4):
            source = delta if mask & (1 << (k-1)) else base
            rows.append(source[..., k, :])
        correction -= det(*rows)
    values = np.r_[0, v[:, 1]]
    assert np.array_equal(values[j], values[:, None] + correction)


def experiment(E, Q, marked=False):
    pts = area.cycle(E, Q)
    q = [Hurwitz.from_eis_coords(u, v) for u, v in area.samples(E, pts)]
    x = coords(q)
    n = len(pts)
    p = np.arange(n)
    t = np.arange(1, n)[:, None]
    path = x[(p[:, None] + t[..., None]*np.arange(4)) % n]
    pair = signature(path)
    v = volume(pair)
    a, b, c, d = np.moveaxis(path, -2, 0)
    assert np.array_equal(v, -det(a, b, c, d))
    assert np.array_equal(signature(path[..., ::-1, :]), -pair)
    assert np.array_equal(v, v[-t, (p+3*t) % n])
    assert np.array_equal(v, v[-t, -p])
    lam = pts.index(E.phi(Q))
    assert np.array_equal(v, v[(lam*t) % n-1, (lam*p) % n])
    assert np.array_equal(v, v[t-1, (-p-3*t) % n])
    # Slide by one group step. Moving the first row to the end is odd.
    delta = v[t-1, (p+t) % n] - v
    assert np.array_equal(delta, -det(b, c, d, a+x[(p+4*t) % n]))
    through_O = ((p[:, None]+t[..., None]*np.arange(4)) % n == 0).any(axis=-1)
    assert np.all(v[through_O] == 0)
    stats = classify(pair, v, through_O)
    stats["through_O"] = int(through_O.sum())
    if marked:
        actions(q[1:5])
        step_addition(x, v)
        print("P=Q, steps 1..6", v[:6, 1])
        print("T=Q, starts 0..10", v[0, :11])
        print("T=Q, signs", Counter(np.sign(v[0]).tolist()))
        print("marked", stats, "distinct signed volumes", len(np.unique(v)))
        print("all signs", Counter(np.sign(v).ravel().tolist()))
        print("distinct sums", len(set(v.sum(axis=1))), "sums T=Q,2Q", v[:2].sum(axis=1))
        print("distinct histograms", len({tuple(sorted(row)) for row in v}))
    return stats


def collision():
    E = Curve.toy(79, 34)
    P, T = (6, 31), (38, 1)
    for _ in range(3):
        pts = [E.add(P, E.mul(j, T)) for j in range(5)]
        uv = area.samples(E, pts)
        u = np.array([[x.a, x.b] for x, _ in uv])
        v = np.array([[y.a, y.b] for _, y in uv])
        mixed = u[:3].T @ v[1:4] - u[1:4].T @ v[:3]
        assert not mixed.any()
        x = coords([Hurwitz.from_eis_coords(a, b) for a, b in uv])
        pair = signature(x[:4])
        assert pair.tolist() == [10, -30, -30, -10, -10, -10]
        assert volume(pair) == 400
        print("CM collision", P, T, "four-edge direction", area.ray(signature(x)))
        P, T = E.phi(P), E.phi(T)


def sweep(limit, all_models):
    aggregate = Counter()
    for p in primerange(7, limit):
        if p % 3 != 1:
            continue
        g = int(primitive_root(p))
        coefficients = range(1, p) if all_models else [pow(g, i, p) for i in range(6)]
        for b in coefficients:
            E = Curve.toy(p, b)
            if E.order > 3 and isprime(E.order):
                stats = experiment(E, E.all_points()[0])
                if stats["ambiguous_zero"] or stats["ambiguous_nonzero"]:
                    print("ambiguous model", p, E.b, stats)
                aggregate.update(stats)
                aggregate["models"] += 1
    print("all coefficients" if all_models else "twist representatives", aggregate)


if __name__ == "__main__":
    experiment(Curve.toy(79, 3), (25, 67), marked=True)
    collision()
    sweep(200, False)
    sweep(110, True)
