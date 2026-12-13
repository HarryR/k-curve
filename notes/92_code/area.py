"""Run python3 -m notes.92_code.area from the repository root."""
from collections import Counter
from math import gcd

import numpy as np
from sympy import isprime, primerange, primitive_root

from draft import Curve, Hurwitz
from draft.cell import cell_symmetries
from draft.hurwitz import HURWITZ_UNITS


def cycle(E, Q):
    pts = [None]
    for _ in range(E.order - 1):
        pts.append(E.add(pts[-1], Q))
    assert len(set(pts)) == E.order and E.add(pts[-1], Q) is None
    return pts


def ray(v):
    d = gcd(*v)
    return tuple(x // d for x in v) if d else None


def samples(E, pts):
    return [tuple(map(E.lift, P or (0, 0))) for P in pts]


def correlation(E, pts):
    # int64 throughout for these toy fields. pts may be in arbitrary order.
    a, b, c, d = np.array([(u.a, u.b, v.a, v.b) for u, v in samples(E, pts)],
                          dtype=np.int64).T.copy()
    index = {P: i for i, P in enumerate(pts)}
    assert len(index) == E.order
    cyclic = all(E.add(P, pts[1]) == R for P, R in zip(pts, pts[1:] + pts[:1]))
    result = {}
    for j, T in enumerate(pts):
        if cyclic:
            x, y = np.roll(c, -j), np.roll(d, -j)
        else:
            perm = [index[E.add(P, T)] for P in pts]
            x, y = c[perm], d[perm]
        result[T] = int((a-b) @ x + b @ y), int(a @ y - b @ x)
    for T, (r, s) in result.items():
        assert result[E.mul(-1, T)] == (-r, -s)
        assert result[E.phi(T)] == (s-r, -r)
    return result


def area(pair):
    a, b = pair
    return 2*(2*a-b), 2*b, -2*b


def census(E, pts):
    values = correlation(E, pts)
    values.pop(None)
    forced = {T for T in values if E.phi(T) == T or E.add(T, T) is None}
    zeros = {T for T, v in values.items() if not any(v)}
    assert forced <= zeros
    vectors = set(values.values()) - {(0, 0)}
    rays = {ray(v) for v in vectors}
    counts = len(forced), len(zeros), len(vectors), len(rays)
    if isprime(E.order) and E.order > 3 and len(rays) < len(values):
        for f in (tuple, ray):
            seen = {}
            for T, v in values.items():
                if f(v) in seen:
                    S = seen[f(v)]
                    print("collision", E.p, E.b, E.order, S, values[S], T, v)
                    break
                seen[f(v)] = T
    return counts


def sweep():
    totals = {}
    short = Counter()
    for p in primerange(7, 200):
        if p % 3 != 1:
            continue
        for i in range(6):
            E = Curve.toy(p, pow(int(primitive_root(p)), i, p))
            f, z, v, r = census(E, [None] + E.all_points())
            group = "tiny" if E.order <= 3 else "prime" if isprime(E.order) else "composite"
            if group == "prime":
                pts = cycle(E, E.all_points()[0])
                q = [Hurwitz.from_eis_coords(u, v) for u, v in samples(E, pts)]
                x = np.array([(h.r2, h.i2, h.j2, h.k2) for h in q])
                edge = edge_table(x, True)
                steps = np.arange(1, E.order)[:, None]
                window = sum(edge[steps-1, (np.arange(E.order)+j*steps) % E.order]
                             for j in range(3))
                unique, _ = distinguish(window)
                short[E.order*(E.order-1) == unique] += 1
                if unique < E.order*(E.order-1):
                    print("ambiguous at three", p, E.b, E.order, unique)
            tally = totals.setdefault(group, Counter())
            tally.update(curves=1, forced=f, extra=z-f, raw=int(v == E.order-1),
                         rays=int(r == E.order-1), shifts=E.order-1)
    print(totals, "three edges", short)
    for p, b in [(541, 2), (1009, 11), (2029, 10), (4003, 2)]:
        E = Curve.j0(p, b)
        assert isprime(E.order)
        Q = next((x, y) for x in range(p) for y in range(p) if E.on_curve((x, y)))
        print(p, b, E.order, census(E, cycle(E, Q)))



def models():
    for b in sorted({5*pow(t, 6, 97) % 97 for t in range(1, 97)}):
        E = Curve.toy(97, b)
        pts = [None] + E.all_points()
        print("model", b, E.order, census(E, pts))
        if b in (5, 90):
            q = [Hurwitz.from_eis_coords(u, v) for u, v in samples(E, pts)]
            reflected = [x.conj() for x in q]
            index = {P: i for i, P in enumerate(pts)}
            joint = set()
            for T in pts[1:]:
                perm = [index[E.add(P, T)] for P in pts]
                A, D = direct(q, perm), direct(reflected, perm)
                joint.add(ray((A.i2, A.j2, A.k2, D.i2, D.j2, D.k2)))
                if b == 90 and T in [(96, 34), (70, 1)]:
                    assert A == Hurwitz(0, -16, -264, 264)
                    print(T, "dual", D)
            print("joint directions", len(joint))


def direct(q, indices):
    total = sum((x.conj()*q[j] for x, j in zip(q, indices)), Hurwitz())
    return total - total.conj()


def symmetry(q):
    indices = list(range(1, len(q))) + [0]
    A = direct(q, indices)
    dual = direct([x.conj() for x in q], indices)
    for r in HURWITZ_UNITS:
        assert direct([r*x for x in q], indices) == A
        assert direct([x*r for x in q], indices) == r.conj()*A*r
    one, i, j, k = [Hurwitz(*row) for row in (2*np.eye(4, dtype=int)).tolist()]
    counts = Counter()
    images = {True: set(), False: set()}
    for g in cell_symmetries():
        left = g(one).conj()
        def h(x):
            return left*g(x)
        proper = h(i)*h(j) == h(k)
        observed = direct(list(map(g, q)), indices)
        assert observed == (h(A) if proper else -h(dual))
        counts[proper] += 1
        images[proper].add(observed)
    assert counts == {True: 576, False: 576}
    print("cell", A, dual, counts, [len(s) for s in images.values()])


def edges(x, y):
    """Doubled imaginary coordinates of B(x,y), inputs also doubled."""
    return x[..., :1]*y[..., 1:] - y[..., :1]*x[..., 1:] - np.cross(x[..., 1:], y[..., 1:])


def composition(x, A):
    n = len(x)
    idx = np.arange(n)
    translated = x[(idx[:, None]+idx) % n]
    for t in idx:
        y = translated[t]
        z = translated[(idx+t) % n]
        defect = edges(y-x, z-y).sum(axis=1)
        assert np.array_equal(A[(idx+t) % n], A[t]+A-defect)
    print("Q, 2Q, defect", A[1]//2, A[2]//2, (2*A[1]-A[2])//2)


def edge_table(x, joint):
    n = len(x)
    starts = np.arange(n)
    steps = np.arange(1, n)[:, None]
    edge = edges(x, x[(starts+steps) % n])
    if joint:
        reflected = x * [1, -1, -1, -1]
        dual = edges(reflected, reflected[(starts+steps) % n])
        edge = np.concatenate([edge, dual], axis=-1)
    return edge


def distinguish(total):
    # Repeated starts for a single step are harmless. A zero has no direction.
    owners = {}
    keys = []
    for t, row in enumerate(total.tolist(), 1):
        for v in row:
            key = ray(v)
            keys.append(key)
            if owners.setdefault(key, t) != t:
                owners[key] = 0
    return sum(bool(k and owners[k]) for k in keys), keys.count(None)


def locality(x, A, joint=False):
    n = len(x)
    starts = np.arange(n)
    steps = np.arange(1, n)[:, None]
    edge = edge_table(x, joint)
    if joint:
        A = np.column_stack([A, np.vstack([np.zeros(3, dtype=int), edge[:, :, 3:].sum(axis=1)])])
    print("joint" if joint else "single", "edges, unique, zero, median cosine")
    total = np.zeros_like(edge)
    full = A[1:, None, :]
    complete = []
    for length in range(1, n+1):
        total += edge[steps-1, (starts+(length-1)*steps) % n]
        assert np.array_equal(total.sum(axis=1), length*A[1:])
        unique, zeros = distinguish(total)
        if unique == n*(n-1):
            complete.append(length)
        if length in (1, 2, 3, 4, 8, 16, 32, 48, 64, 80, 96, 97):
            den = np.linalg.norm(total, axis=-1)*np.linalg.norm(full, axis=-1)
            dot = (total*full).sum(axis=-1)
            print(length, unique, zeros, np.median(dot[den>0]/den[den>0]))
    assert complete == (list(range(3, n+1)) if joint else [41, 67, 75, 97])
    print("all unique", "3 through 97" if joint else complete)


def spectrum(uv, C, lam):
    a, b, c, d = np.array([(u.a, u.b, v.a, v.b) for u, v in uv]).T
    u, v, w, z = np.fft.fft([a, b, c, d])
    F = np.stack([(u-v).conj()*w + v.conj()*z, u.conj()*z-v.conj()*w], axis=1)
    assert np.max(abs(F.real)) < 1e-8
    assert np.max(abs(np.fft.ifft(F, axis=0)-C)) < 1e-8
    r, s = F.imag.T
    energy = r*r-r*s+s*s
    n = len(C)
    assert np.allclose(energy, energy[np.arange(n)*lam % n])
    power = energy[1:n//2+1]
    assert min(power) > 1e-8
    order = np.argsort(-power)
    shares = np.cumsum(power[order])/power.sum()
    print("lambda", lam, "modes", order[:9]+1, "shares", shares[2:9:3],
          "thresholds", np.searchsorted(shares, [.5, .9, .99])+1)


def fixture():
    E = Curve.toy(79, 3)
    Q = (25, 67)
    pts = cycle(E, Q)
    uv = samples(E, pts)
    q = [Hurwitz.from_eis_coords(u, v) for u, v in uv]
    C = list(correlation(E, pts).values())
    A = 2*np.array(list(map(area, C)))
    assert len(set(map(ray, A[1:]))) == 96
    for j, row in enumerate(A.tolist()):
        assert direct(q, np.roll(np.arange(E.order), -j)) == Hurwitz(0, *row)
    x = np.array([(h.r2, h.i2, h.j2, h.k2) for h in q])
    print("C(Q)", C[1])
    symmetry(q)
    composition(x, A)
    locality(x, A)
    locality(x, A, joint=True)
    spectrum(uv, C, pts.index(E.phi(Q)))


if __name__ == '__main__':
    sweep()
    models()
    fixture()
