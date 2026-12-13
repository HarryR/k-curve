"""Three edge observations and their differences. Run python3 -m notes.94_code.moments."""
from collections import Counter
from importlib import import_module

import numpy as np
from sympy import isprime, primerange, primitive_root

from draft import Curve, Hurwitz

vol = import_module("notes.93_code.volume")
area = vol.area


def moments(edges):
    a, b, c = edges
    return a+b+c, c-a, a-2*b+c


def summarize(edges):
    """Length and moments about the block center, in half-edge units."""
    n = len(edges)
    w = 2*np.arange(n) - (n-1)
    return n, edges.sum(axis=0), w @ edges, (w*w) @ edges


def merge(left, right):
    m, a, b, c = left
    n, d, e, f = right
    return (m+n, a+d, b-n*a+e+m*d,
            c-2*n*b+n*n*a + f+2*m*e+m*m*d)


def check_blocks(edges):
    for n in range(1, len(edges)+1):
        block = edges[:n]
        full = summarize(block)
        _, s, u, w = full
        if n == 3:
            total, first, second = moments(block)
            assert np.array_equal(total, s) and np.array_equal(2*first, u)
            assert np.array_equal(4*(2*s+second), 3*w)
        assert np.array_equal(np.stack(summarize(-block[::-1])[1:]), np.stack([-s, u, -w]))
        for cut in range(1, n):
            combined = merge(summarize(block[:cut]), summarize(block[cut:]))
            assert combined[0] == n and np.array_equal(np.stack(combined[1:]), np.stack(full[1:]))


def ambiguous(x, labels, normalize=True):
    """Flag observations owned by different steps. Zero has no ray."""
    zero = ~(x != 0).any(axis=1)
    if normalize:
        x = x // np.maximum(1, np.gcd.reduce(x, axis=1))[:, None]
    x = np.ascontiguousarray(x)
    keys = x.view(np.dtype((np.void, x.strides[0]))).ravel()
    _, first, group = np.unique(keys, return_index=True, return_inverse=True)
    group = group.ravel()
    conflicts = labels != labels[first[group]]
    shared = np.zeros(len(first), dtype=bool)
    shared[group[conflicts]] = True
    return shared[group] | (zero & normalize)


def join(*cols):
    return np.column_stack(cols)


def experiment(E, Q, show=False):
    pts = area.cycle(E, Q)
    x = vol.coords([Hurwitz.from_eis_coords(u, v) for u, v in area.samples(E, pts)])
    n = len(x)
    t = np.repeat(np.arange(1, n), n)
    p = np.tile(np.arange(n), n-1)
    table = area.edge_table(x, True)
    edges = [table[t-1, (p+j*t) % n] for j in range(3)]
    s, f, h = moments(edges)
    rev = (n-1-t)*n + (p+3*t) % n
    assert np.array_equal(s[rev], -s) and np.array_equal(f[rev], f)
    assert np.array_equal(h[rev], -h)
    assert np.array_equal(2*s+h-3*f, 6*edges[0])
    assert np.array_equal(s-h, 3*edges[1])
    assert np.array_equal(2*s+h+3*f, 6*edges[2])
    assert np.array_equal(s, vol.signature(x[(p[:, None]+t[:, None]*np.arange(4)) % n]))
    endpoint = vol.signature(x[join(p, (p+3*t) % n)])
    stats = Counter(models=1, windows=len(p))
    stats['closed'] = int(ambiguous(s-endpoint, t).sum())
    stats['sum plus chord'] = int(ambiguous(s+endpoint, t).sum())
    for name, obs in [('S', s), ('F', f), ('H', h), ('FH', join(f, h))]:
        mask = ambiguous(obs, t)
        stats[name] = int(mask.sum())
        if name == 'S':
            base = mask
        if name == 'F':
            assert mask.all()
    if show:
        check_blocks(np.roll(table[0], -1, axis=0))
        print("marked S F H (doubled)", s[1], f[1], h[1])
    # Adding columns can only split a nonzero ray. Zero rows stay in the subset.
    if base.any():
        labels = t[base]
        a, b, c = s[base], f[base], h[base]
        for name, obs in [('SF', join(a, b)), ('SH', join(a, c)), ('SFH', join(a, b, c))]:
            mask = ambiguous(obs, labels)
            stats[name] = int(mask.sum())
        stats['raw SFH'] = int(ambiguous(join(a, b, c), labels, False).sum())
        stats['raw S'] = int(ambiguous(a, labels, False).sum())
        stats['O residual'] = int((((p[base, None]+labels[:, None]*np.arange(4)) % n == 0)
                                   .any(axis=1) & mask).sum())
        for j in range(12):
            stats['extra'+str(j)] = int(ambiguous(join(a, join(b, c)[:, j]), labels).sum())
        chord = endpoint[base]
        for j in range(6):
            stats['chord'+str(j)] = int(ambiguous(join(a, chord[:, j]), labels).sum())
            stats['raw F'+str(j)] = int(ambiguous(join(a, b[:, j]), labels, False).sum())
        stats['S chord'] = int(ambiguous(join(a, chord), labels).sum())
        stats['SFH chord'] = int(ambiguous(join(a, b, c, chord), labels).sum())
        print("model", E.p, E.b, {k: stats[k] for k in ['S','SF','SH','SFH','raw SFH','O residual','S chord']})
        if mask.any():
            i = np.flatnonzero(mask)[0]
            ray = area.ray(join(a, b, c)[i])
            for k in np.flatnonzero(mask):
                if area.ray(join(a, b, c)[k]) == ray:
                    print("residual", pts[p[base][k]], pts[labels[k]], a[k], b[k], c[k])
        if (E.p, E.b) == (79, 34):
            for P, T in [((6,31),(38,1)), ((14,31),(36,1)), ((59,31),(5,1))]:
                k = (pts.index(T)-1)*n + pts.index(P)
                print("CM", P, T, s[k], f[k], h[k])
    return stats


def sweep(limit, all_models, start=7):
    total = Counter()
    for p in primerange(start, limit):
        if p % 3 != 1:
            continue
        g = int(primitive_root(p))
        for b in (range(1, p) if all_models else [pow(g, j, p) for j in range(6)]):
            E = Curve.toy(p, b)
            if E.order > 3 and isprime(E.order):
                total.update(experiment(E, E.all_points()[0]))
    print("all models" if all_models else "twist representatives", start, limit, total)


if __name__ == '__main__':
    print(experiment(Curve.toy(79, 3), (25, 67), show=True))
    sweep(200, False)
    sweep(110, True)
    sweep(200, True, 110)
