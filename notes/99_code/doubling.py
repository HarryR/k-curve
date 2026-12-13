"""Exact tests for doubling and CM transport of the abscissa primitive.

Run python3 -m notes.99_code.doubling from the repository root.
"""
from collections import Counter
from importlib import import_module

import numpy as np
from sympy import isprime, primerange, primitive_root

from draft import Curve

kernel = import_module("notes.98_code.residuals").kernel
slope_primitive = import_module("notes.97_code.telescope").zeta


def rank(rows, p):
    matrix = np.stack(rows, axis=1)
    return len(rows) - kernel(matrix, p).shape[1]


def primitive(x, step, p):
    """Indexed reference walk, returned in point order, not traversal order."""
    order = np.arange(len(x))*step % len(x)
    path = x[order]
    assert path.sum() % p == 0 and len(set(order)) == len(x)
    values = np.empty_like(path)
    values[order] = np.cumsum(np.r_[0, path[:-1]]) % p
    return values


def ladder(n, lam):
    """First return of 2^j to the six units, and to the two signs."""
    units = {sign*pow(lam, i, n) % n: (sign, i)
             for sign in (1, -1) for i in range(3)}
    first = None
    d = 1
    for j in range(1, n):
        d = 2*d % n
        if first is None and d in units:
            first = j, *units[d]
        if d in (1, n-1):
            return first, (j, 1 if d == 1 else -1)
    raise AssertionError("no doubling return")


def increment(values, p):
    return (np.roll(values, -1)-values) % p


def kernel_terms(E, pts, u, doubled, tau):
    """Compare the transported primitives with the extra terms from the kernels."""
    p = E.p
    two = [0]
    three = [0]
    for a, b in pts[1:]:
        two.append(-9*E.b*a*pow(b*b, -1, p) % p)
        three.append(4*E.b*pow(a*a, -1, p) % p)
    assert np.array_equal(increment(4*doubled-u, p), two)
    assert np.array_equal(increment((1-E.beta)**2*tau-u, p), three)
    assert np.array_equal(primitive(np.array(two), 1, p), (4*doubled-u) % p)
    assert np.array_equal(primitive(np.array(three), 1, p), ((1-E.beta)**2*tau-u) % p)


def cm_components(values, lam, beta, p):
    idx = np.arange(len(values))
    parts = []
    for k in range(3):
        part = sum(pow(beta, -k*i, p)*values[lam**i*idx % len(values)] for i in range(3))
        part = part*pow(3, -1, p) % p
        assert np.array_equal(part[lam*idx % len(values)], pow(beta, k, p)*part % p)
        parts.append(part)
    assert np.array_equal(sum(parts) % p, values)
    return parts


def verify(E, Q, marked=False):
    n, p, beta = E.order, E.p, E.beta
    pts = [None]
    for _ in range(n-1):
        pts.append(E.add(pts[-1], Q))
    assert E.add(pts[-1], Q) is None and len(set(pts)) == n
    lam = pts.index(E.phi(Q))
    j = np.arange(n)
    assert (1+lam+lam**2) % n == 0
    x = np.array([P[0] if P else 0 for P in pts])
    assert np.array_equal(x[lam*j % n], beta*x % p)
    assert all(E.add(P, P) == pts[2*i % n] for i, P in enumerate(pts))
    u = primitive(x, 1, p)
    z = [slope_primitive(E, P) for P in pts]
    for i, P in enumerate(pts[1:], 1):
        a, b = P
        tangent = 3*a*a*pow(2*b, -1, p) % p
        assert z[2*i % n] == (2*z[i]+tangent) % p
        assert x[2*i % n] == (tangent**2-2*a) % p
    assert np.array_equal(primitive(x, lam, p)[lam*j % n], beta*u % p)
    assert np.array_equal(u[lam*j % n], beta*primitive(x, lam*lam % n, p) % p)
    assert np.array_equal(primitive(x, -1, p)[-j], u)
    # The crossing primitive counts positions relative to its own step.
    v = np.where(j == 0, 0, n-j) % p
    assert np.array_equal((v[2*j % n]-2*v) % p, np.where((j > 0) & (2*j < n), -n, 0) % p)
    for d in (2, lam, 1-lam):
        assert np.array_equal(primitive(n*(j == 0)-1, d, p)[d*j % n], v)

    # d and j denote multiples of the fixed reference Q. In A_d both
    # the argument and the step change. In B_d the step stays Q.
    half = (n+1)//2
    centered = (2*u+x) % p
    assert np.array_equal(centered[-j], -centered % p)
    assert np.array_equal(u[(1-j) % n], -u % p)

    (r, sign, power), (s, direction) = ladder(n, lam)
    A, B = [], []
    for i in range(s+1):
        d = pow(2, i, n)
        A.append(primitive(x, d, p)[d*j % n])
        B.append(centered[d*j % n])
        if i:
            assert np.array_equal(A[i-1][2*j % n], (A[i]+A[i][(j+half) % n]) % p)
    scale = pow(beta, power, p)
    assert np.array_equal(A[r], scale*A[0] % p)
    assert np.array_equal(B[s], direction*B[0] % p)
    tau = (1-lam) % n
    assert all(E.tau(P) == pts[tau*i % n] for i, P in enumerate(pts))
    transported_tau = primitive(x, tau, p)[tau*j % n]
    kernel_terms(E, pts, u, A[1], transported_tau)
    # Telescope the accumulated two-torsion corrections over one unit return.
    errors = [(4*A[i+1]-A[i]) % p for i in range(r)]
    factor = (pow(4, r, p)*scale-1) % p
    weighted = sum(pow(4, i, p)*v for i, v in enumerate(errors)) % p
    assert np.array_equal(weighted, factor*u % p)
    if factor:
        assert np.array_equal(pow(factor, -1, p)*weighted % p, u)
    else:
        print("zero return factor", p, E.b, n)
    parts = cm_components(centered, lam, beta, p)
    for k, part in enumerate(parts):
        assert np.array_equal(part[pow(2, r, n)*j % n],
                              (sign*pow(beta, power*k, p)*part) % p)
    # Check the closed distribution relation after canceling whole periods.
    assert u.sum() % p == 0
    width = pow(2, r, n)
    offsets = np.arange(width)*pow(width, -1, n) % n
    assert np.array_equal(u[width*j % n], scale*u[(j[:, None]+offsets) % n].sum(axis=1) % p)
    a_rank, b_rank = rank(A[:r], p), rank(B[:s], p)
    if marked:
        print("beta, lambda", beta, lam)
        print("return to units", r, sign, power, "return to signs", s, direction)
        print("ranks, transported and fixed", a_rank, b_rank)
        print("CM rank, fixed Q", rank([centered[pow(lam, i, n)*j % n] for i in range(3)], p))
        print("centered CM component ranks",
              [rank([part[pow(2, i, n)*j % n] for i in range(r)], p) for part in parts])
        print("centered CM components at 4Q", [int(part[4]) for part in parts])
        print("4 U_2Q(8Q) - U_Q(4Q)", (4*A[1][4]-u[4]) % p)
        print("return factor, weighted sum at 4Q", factor, weighted[4])
        print("j, P, U_Q(P), U_Q(2P), U_2Q(2P), U_2Q(2P+Q), U_Q(phi P), U_phiQ(phi P)")
        for i in (1, 2, 3, 4, 5, half):
            print(i, pts[i], u[i], u[2*i % n], A[1][i], A[1][(i+half) % n],
                  u[lam*i % n], beta*u[i] % p)
        print("transported P=4Q", [int(a[4]) for a in A[:r+1]])
    return r, a_rank, s, b_rank, factor


if __name__ == "__main__":
    verify(Curve.toy(79, 3), (25, 67), True)
    stats = Counter()
    for p in primerange(7, 200):
        if p % 3 != 1:
            continue
        root = int(primitive_root(p))
        for i in range(6):
            E = Curve.toy(p, pow(root, i, p))
            if E.order < 7 or not isprime(E.order) or E.order == p:
                continue
            r, a, s, b, factor = verify(E, E.all_points()[0])
            stats.update(models=1, points=E.order, full_A=int(r == a), full_B=int(s == b),
                         invertible=int(bool(factor)))
            print(p, E.b, E.order, r, a, s, b)
    print(stats)
