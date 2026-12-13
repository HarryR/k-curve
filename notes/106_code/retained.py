"""Run python3 -Werror -m notes.106_code.retained [--example] from the repository root."""
import argparse
from importlib import import_module
from itertools import combinations_with_replacement

import numpy as np
from sympy import isprime, n_order, primerange, primitive_root

from draft import Curve

orbits = import_module("notes.105_code.orbits")
kernel = import_module("notes.98_code.residuals").kernel
planes = import_module("notes.96_code.potential")


def total(E):
    """Sum over the nonidentity c fibers, from the cubic period in note 100."""
    p = E.p
    kappa = pow(-E.b, (p-1)//3, p)
    return (kappa*kappa-1)*pow(6, -1, p) % p


def centered_sum(E, c):
    """Assume two projected cycles of the same length. Stream the first coordinate only."""
    x, s = c, 0
    for _ in range((E.order-1)//12):
        s = (s+x) % E.p
        x = orbits.double(E, x)
    if x != c:
        raise ValueError("expected a return after (N-1)/12 doublings")
    return (2*s-total(E)) % E.p


def vertices(E, c):
    """Two rows with starts X and psi(X). Each vertex is (c, g(c))."""
    first = orbits.orbit(E, c)
    second = orbits.orbit(E, first[0][1])
    assert len(first) == len(second) == (E.order-1)//12
    assert {x for x, _ in first}.isdisjoint(x for x, _ in second)
    return np.array([first, second], dtype=np.int64)


def edges(V, p):
    x, y = V[:, :, 0], V[:, :, 1]
    return (x*np.roll(y, -1, axis=1)-y*np.roll(x, -1, axis=1)) % p


def shifts(V):
    """Rows are all starts, columns are each signal at offsets 0 through r-1."""
    n, r = V.shape[:2]
    return np.column_stack([np.roll(V, -j, axis=1).reshape(n*r, -1) for j in range(r)])


def rank(M, p):
    return M.shape[1]-kernel(M, p).shape[1]


def example(E, P):
    c = orbits.tangent.encode(E, P)[0]
    V = vertices(E, c)
    T = total(E)
    print("sum over all fibers", T)
    for row in V.tolist():
        x = row[0][0]
        B = centered_sum(E, x)
        A = orbits.area(E.p, row)
        print("start", x, "sum", sum(u for u, _ in row) % E.p, "centered", B,
              "area", A, "area after squaring", orbits.area(E.p, [(u*u, v*v) for u, v in row]))
        assert A == 48*B % E.p
    print("first edge sequence", edges(V, E.p)[0].tolist())


def check_lift(E, P):
    """Compare note 93 and note 96 coordinates on both full doubling cycles."""
    n = (E.order-1)//2
    r = n//6
    rows = []
    for X in (P, orbits.psi(E, P)):
        path = [X]
        for _ in range(n):
            path.append(E.add(path[-1], path[-1]))
        assert path[-1] == X and len(set(path)) == n
        x = np.stack([planes.point_vector(E, A) for A in path])
        wedge = planes.wedge(x[:-1], x[1:])
        assert np.array_equal(wedge.sum(axis=0) @ planes.PAIR,
                              planes.vol.signature(planes.vol.coords(list(map(planes.hurwitz, x)))))
        assert not wedge.sum(axis=0)[2:].any()
        assert np.array_equal(wedge[:, :2], np.tile(wedge[:r, :2], (6, 1)))
        rows.append(wedge[:r, :2])
    W = np.stack(rows)
    a, b = W.sum(axis=1)
    assert (a+b).tolist() == [-14, -26] and (a-b).tolist() == [56, -18]
    print("within-limb mean", ((a+b)//2).tolist(), "signed part", ((a-b)//2).tolist())
    # Rank modulo 1009 also certifies full rank over the rationals.
    assert rank(shifts(W), 1009) == 2*r
    assert rank(shifts(W), E.p) == 2*r


def check_local(E, V):
    p = E.p
    r = V.shape[1]
    X = np.concatenate((V, np.roll(V, -1, axis=1)), axis=2).reshape(2*r, 4)
    sign = np.repeat([1, -1], r)
    columns = [np.ones(2*r, dtype=np.int64)]
    ranks = []
    for degree in (1, 2, 3):
        for idx in combinations_with_replacement(range(4), degree):
            columns.append(np.prod(X[:, idx], axis=1) % p)
        M = np.column_stack(columns)
        ranks.append((rank(M, p), rank(np.column_stack((M, sign)), p)))
    print("local polynomial ranks before/after target", ranks)
    assert ranks == [(5, 6), (15, 16), (16, 16)]
    # A high-degree nonlinear control, the quadratic character of a shifted c.
    for a in range(p):
        values = [pow(int(x)-a, (p-1)//2, p) for x in X[:, 0]]
        assert len(set(values[:r])) > 1 or len(set(values[r:])) > 1 or values[0] == values[r]
    assert (edges(V**2 % p, p).sum(axis=1) % p).tolist() == [20, 47]


def missing_mode(E, V, M):
    """The one dependent column combination on the order-1009, p=967 example."""
    p = E.p
    r = V.shape[1]
    w = 97
    assert (p, r) == (967, 84) and pow(w, 7, p) == 1 and w != 1
    t = pow(w, 3, p)
    weights = np.array([pow(w, j, p) for j in range(r)], dtype=np.int64)
    coeff = np.array([t, 1], dtype=np.int64)
    relation = (weights[:, None]*coeff % p).ravel()
    assert not ((M @ relation) % p).any()
    kept = (1-weights[:, None])*coeff % p
    assert np.count_nonzero(kept.any(axis=1)) == 72
    out = M @ kept.ravel() % p
    centered = (2*out-(t+1)*total(E))*pow(t-1, -1, p) % p
    target = [centered_sum(E, int(c)) for c in V[:, :, 0].ravel()]
    assert np.array_equal(centered, target)


def check_cycles(E, V):
    p = E.p
    r = V.shape[1]
    X = V[:, :, 0]
    sums = X.sum(axis=1) % p
    assert sums.sum() % p == total(E)
    B = (2*sums-total(E)) % p
    e = edges(V, p)
    A = e.sum(axis=1) % p
    assert A[0] and B[0] and A.sum() % p == B.sum() % p == 0
    factor = int(A[0])*pow(int(B[0]), -1, p) % p
    assert np.array_equal(A, factor*B % p)
    assert all(centered_sum(E, int(x)) == b for row, b in zip(X, B) for x in row)
    for signal in (X, e):
        # Both r by r cyclic matrices separately have full rank.
        assert all(rank(shifts(row[None, :]), p) == r for row in signal)
    M = shifts(V)
    joint = rank(M, p)
    if joint < 2*r:
        assert joint == 2*r-1
        missing_mode(E, V, M)
    else:
        assert p != 967
    print("p, N, r", p, E.order, r, "centered", B.tolist(), "factor", factor, "joint rank", joint)


def controls():
    """Select all exchanged pairs in the note 105 sweep independently by group orders."""
    count = 0
    for p in primerange(7, 2000):
        if p % 3 != 1:
            continue
        root = int(primitive_root(p))
        for i in range(6):
            E = Curve.j0(p, pow(root, i, p))
            n = E.order
            if n == p or n % 12 != 1 or not isprime(n) or 2*n_order(2, n) != n-1:
                continue
            lam = E.glv_lambda()
            if pow(lam*lam-lam, (n-1)//2, n) == 1:
                continue
            V = vertices(E, min(orbits.projected_points(E)))
            check_cycles(E, V)
            count += 1
    assert count == 8


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true", help="run only the two marked cycles")
    args = parser.parse_args()
    curve, point = Curve.j0(79, 3), (39, 25)
    example(curve, point)
    if not args.example:
        check_lift(curve, point)
        check_local(curve, vertices(curve, 70))
        controls()
