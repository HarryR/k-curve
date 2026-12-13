"""Two residuals of the projected area. Run python3 -m notes.98_code.residuals."""
from importlib import import_module
from itertools import product

import numpy as np
from sympy import isprime, primerange, primitive_root

from draft import Curve

chord = import_module("notes.97_code.telescope")


def local(E, Q, P):
    """The primitive after changing only the field observation at O."""
    a, b = Q
    x, y = P or (0, 0)
    return (a*y+3*b*x-6*a*a*chord.zeta(E, P)) % E.p


def edge(P, R, t, p):
    x, y = P or (t, 0)
    X, Y = R or (t, 0)
    return (x*Y-y*X) % p


def squared_defect(E, A, B, C):
    m = chord.slope
    return (m(E, A, B)**2 + m(E, E.add(A, B), C)**2
            - m(E, B, C)**2 - m(E, A, E.add(B, C))**2) % E.p


def basis(rows, degree, p):
    """Affine coordinate ring, y^2 eliminated. Weights x=2, y=3, Z=1."""
    x, y, z = rows.T
    cols = []
    for i in range(degree//2+1):
        for j in (0, 1):
            for k in range(degree-2*i-3*j+1):
                v = np.ones(len(rows), dtype=np.int64)
                for var, exponent in ((x, i), (y, j), (z, k)):
                    for _ in range(exponent):
                        v = v*var % p
                cols.append(v)
    return np.column_stack(cols)


def kernel(M, p):
    """Right kernel over the toy prime field."""
    A = M.copy() % p
    pivots = []
    for col in range(A.shape[1]):
        i = len(pivots)
        nz = np.flatnonzero(A[i:, col])
        if not len(nz):
            continue
        A[[i, i+nz[0]]] = A[[i+nz[0], i]]
        A[i] = A[i]*pow(int(A[i, col]), -1, p) % p
        factors = A[:, col].copy()
        factors[i] = 0
        A = (A-factors[:, None]*A[i]) % p
        pivots.append(col)
    free = sorted(set(range(A.shape[1])) - set(pivots))
    K = np.zeros((A.shape[1], len(free)), dtype=np.int64)
    K[free, :] = np.eye(len(free), dtype=np.int64)
    K[pivots, :] = -A[:len(pivots), free] % p
    assert not (M @ K % p).any()
    return K


def fit(rows, targets, p):
    """Both numerator and denominator must work everywhere on the affine set."""
    rng = np.random.default_rng(98)
    first_poly = [None, None]
    first_ratio = [None, None]
    for degree in range(1, 22):
        D = basis(rows, degree, p)
        n = D.shape[1]
        rank = n-kernel(D, p).shape[1]
        augmented = np.column_stack([D, targets])
        gain = n+targets.shape[1]-kernel(augmented, p).shape[1]-rank
        for i, y in enumerate(targets.T):
            if first_poly[i] is None:
                relations = kernel(np.column_stack([D, -y]), p)
                if relations[-1].any():
                    first_poly[i] = degree
            if first_ratio[i] is not None:
                continue
            K = kernel(np.column_stack([D, -y[:, None]*D]), p)
            den = D @ K[n:] % p
            if not den.any(axis=1).all():
                continue
            # A kernel alone does not guarantee a valid rational function.
            for _ in range(128):
                v = K @ rng.integers(p, size=K.shape[1]) % p
                q = D @ v[n:] % p
                if q.all():
                    assert not ((D @ v[:n]-y*q) % p).any()
                    first_ratio[i] = degree
                    break
            else:
                raise AssertionError("ratio feasibility undecided")
        print("weight, columns, rank, gain", degree, n, rank, gain)
        if rank == len(rows):
            break
    print("first polynomial, first ratio for [U,V]", first_poly, first_ratio)


def correction_test(E, pts, U, V):
    """Check the rational short-arc formula and carry on all pairs."""
    n, p = E.order, E.p
    idx = np.arange(n)
    arc = np.zeros(n, dtype=int)
    for j in range(1, n):
        arc += np.roll(np.array([(P or (0, 0))[0] for P in pts]), 1-j)
        du = (np.roll(U, -j)-U-U[j]) % p
        dv = (np.roll(V, -j)-V-V[j]) % p
        assert np.array_equal(du, (arc-U[j]) % p)
        assert np.array_equal(dv, np.where((idx > 0) & (idx+j <= n), -n, 0) % p)
    j = n//5
    print("stride, rational correction lower bounds for U,V",
          j, min(2*j, n-3*j), n//2)


def verify(E, Q, marked=False):
    """Full walks are controls, not a fast way of constructing primitives."""
    p, n = E.p, E.order
    a, b = Q
    pts = [None]
    for _ in range(n-1):
        pts.append(E.add(pts[-1], Q))
    assert len(set(pts)) == n and E.add(pts[-1], Q) is None
    x = np.array([(P or (0, 0))[0] for P in pts])
    I = np.arange(n) == 0
    z = [chord.zeta(E, P) for P in pts]
    F = np.array([local(E, Q, P) for P in pts])
    c = chord.constant(E, Q)

    def integral(increments):
        assert sum(increments) % p == 0
        return np.cumsum(np.r_[0, increments[:-1]]) % p

    U = integral(x)
    V = integral(n*I-1)
    assert np.array_equal(V[1:], (n-np.arange(1, n)) % p)
    neg = (-np.arange(n)) % n
    assert not ((U[neg]+U+x) % p).any()
    assert not ((V[neg]+V-n*(~I)) % p).any()
    assert U[(n+1)//2] == 0
    assert V[(n+1)//2] == (n-1)//2 % p

    readings = {}
    for t in (0, 10*a % p, 1):
        k = np.array([edge(P, pts[(j+1) % n], t, p) for j, P in enumerate(pts)])
        period = int(k.sum() % p)
        h = (t-10*a)*b
        assert period == (n*c+2*h) % p
        assert not ((k-(np.roll(F, -1)-F+c+6*b*x+h*(I.astype(int)+np.roll(I, -1)))) % p).any()
        g = integral(n*k-period)
        expected = n*(F+h*(I.astype(int)-1))+6*b*n*U+2*h*V
        assert np.array_equal(g, expected % p)
        readings[t] = g, period
    original, w = readings[0]
    adjusted, w_adj = readings[10*a % p]
    assert w == chord.period(E, Q)
    assert not ((original-adjusted-10*a*b*(n*(~I)-2*V)) % p).any()
    if marked:
        correction_test(E, pts, U, V)
        print("t, periods", 10*a % p, w, w_adj)
        for j in (0, 1, 2, 4, n//2, n//2+1, n-4):
            print("j, P, U, V, g, adjusted", j, pts[j], U[j], V[j], original[j], adjusted[j])
        print("distinct U,V,pair", len(set(U)), len(set(V)), len(set(zip(U, V))))
        for A, B, C in product(pts[1:6], repeat=3):
            defect = squared_defect(E, A, B, C)
            if defect:
                print("m^2 cocycle failure", A, B, C, defect)
                break
        rows = np.array([(*P, v) for P, v in zip(pts[1:], z[1:])])
        fit(rows, np.column_stack([U, V])[1:], p)


if __name__ == "__main__":
    verify(Curve.toy(79, 3), (25, 67), True)
    models = points = 0
    for p in primerange(7, 200):
        if p % 3 != 1:
            continue
        root = int(primitive_root(p))
        for i in range(6):
            E = Curve.toy(p, pow(root, i, p))
            if E.order >= 7 and isprime(E.order) and E.order != p:
                verify(E, E.all_points()[0])
                models += 1
                points += E.order
    print("controls, points", models, points)
