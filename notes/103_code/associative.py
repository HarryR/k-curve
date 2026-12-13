"""Run python3 -m notes.103_code.associative [--example] from the repository root."""
import argparse
from functools import partial
from importlib import import_module

import numpy as np
from sympy import Matrix

from draft import Curve, Hurwitz

chord = import_module("notes.97_code.telescope")
volume = import_module("notes.93_code.volume")
rank = import_module("notes.99_code.doubling").rank

ONE = (1, 0, 0, 0, 0, 0, 0)  # coefficients in ascending order, modulo t^7


def repeat(join, unit, length):
    """Nonempty binary power for any associative join."""
    if length < 1:
        raise ValueError("expected a positive number of repeats")
    block = unit
    for bit in bin(length)[3:]:
        block = join(block, block)
        if bit == "1":
            block = join(block, unit)
    return block


def product(p, a, b):
    return tuple(sum(a[i]*b[k-i] for i in range(k+1)) % p for k in range(7))


def line(E, P, Q, R):
    """Normalized line divided by its vertical, with R = P + Q."""
    if P is None or Q is None:
        return ONE
    if R is None:
        return (1, 0, -P[0] % E.p, 0, 0, 0, -E.b % E.p)
    m = chord.slope(E, P, Q)
    intercept = (P[1] - m*P[0]) % E.p
    # Divide 1 + m*t + intercept*t^3 by 1 - x(R)*t^2.
    f = [1, m, 0, intercept, 0, 0, 0]
    for k in range(2, 7):
        f[k] = (f[k] + R[0]*f[k-2]) % E.p
    return tuple(f)


def merge(E, left, right):
    P, a = left
    Q, b = right
    R = E.add(P, Q)
    return R, product(E.p, product(E.p, a, b), line(E, P, Q, R))


def advance(E, P, Q, length):
    if length == 0:
        return P, ONE
    block = repeat(partial(merge, E), (Q, ONE), length)
    return merge(E, (P, ONE), block)


def scale(p, u, P):
    return (u*u*P[0] % p, u**3*P[1] % p) if P else None


def transport(p, u, f):
    return tuple(c*pow(u, k, p) % p for k, c in enumerate(f))


def unit(E, k):
    """One positive tick acts by (x,y) -> (beta*x,-y)."""
    return pow(-E.beta**2, k % 6, E.p)


def compose(E, left, right):
    """Move in the current frame, then turn. Retain signed integer ticks."""
    P, a, k = left
    Q, b, j = right
    u = unit(E, k)
    R, f = merge(E, (P, a), (scale(E.p, u, Q), transport(E.p, u, b)))
    return R, f, k+j


def turning_walk(E, P, Q, ticks, length):
    if length == 0:
        return P, ONE, 0
    block = repeat(partial(compose, E), (Q, ONE, ticks), length)
    return compose(E, (P, ONE, 0), block)


def readings(p, f):
    """Positive-degree coefficients of t*f'/f. Invertible through degree 6 for p>6."""
    h = [0]
    for k in range(1, 7):
        h.append((k*f[k] - sum(h[j]*f[k-j] for j in range(1, k))) % p)
    return tuple(h[1:])


def potential(E, P):
    if P is None:
        return (0,)*5
    x, y = P
    return tuple(a % E.p for a in (x, -y, x*x, -x*y, x**3+3*E.b))


def duration_residue(E, P, Q, R, f):
    """Requires the observed series of a constant-step walk, and a nonzero step."""
    if Q is None:
        raise ValueError("a stationary step gives no duration information")
    i = 0 if Q[0] else 1
    diff = potential(E, R)[i] - potential(E, P)[i] - readings(E.p, f)[1+i]
    return diff * pow(potential(E, Q)[i], -1, E.p) % E.p


def lift(E, P):
    return Hurwitz.from_eis_coords(*map(E.lift, P or (0, 0)))


def pair(x, y):
    """Actual Hamilton components. Each antisymmetrization doubles the imaginary part."""
    a, d = x.conj()*y, x*y.conj()
    return np.array([a.i2, a.j2, a.k2, d.i2, d.j2, d.k2], dtype=object)


def join_arcs(left, right):
    """Displacement and path minus chord in the lifted four-space."""
    d, a = left
    e, b = right
    return d+e, a+b+pair(d, e)


def arc(path):
    """Summarize an observed nonempty list of lifted vertices."""
    state = path[0]-path[0], np.zeros(6, dtype=object)
    for x, y in zip(path, path[1:]):
        state = join_arcs(state, (y-x, np.zeros(6, dtype=object)))
    return state


def turning_area(E, P, Q, ticks, length):
    """Exact area for a repeated step with a nonidentity turn, using at most six edges."""
    p, u = E.p, unit(E, ticks)
    if length < 0 or u == 1:
        raise ValueError("expected a nonnegative length and a nonidentity turn")
    R, frame = P, 1
    prefix = [np.zeros(6, dtype=object)]
    for _ in range(6):
        S = E.add(R, scale(p, frame, Q))
        prefix.append(prefix[-1] + pair(lift(E, R), lift(E, S)))
        R, frame = S, frame*u % p
        if frame == 1:
            break
    assert R == P and frame == 1
    turns, remainder = divmod(length, len(prefix)-1)
    return turns*prefix[-1] + prefix[remainder]


def join_profiles(left, right):
    """Block displacement in cycle indices and exact area at every possible start."""
    t, f = left
    u, g = right
    return (t+u) % len(f), f + np.roll(g, -t, axis=0)


def turning_example(E, Q):
    # Choose P so the first step Q takes P to u.P. Reverse around the same P.
    p = E.p
    P = scale(p, unit(E, -2), Q)
    for sign in (1, -1):
        turn = unit(E, sign)
        path = [scale(p, pow(turn, j, p), P) for j in range(7)]
        step = E.add(path[1], E.mul(-1, P))
        if sign == 1:
            assert step == Q
        state = turning_walk(E, P, step, sign, 6)
        assert state == (P, (1, 0, 0, 0, 0, 0, 8), 6*sign)
        assert state[2] % 12 == 6 and unit(E, state[2]) == 1
        _, area = arc([lift(E, A) for A in path])
        assert area.tolist() == [18*sign]*3 + [-18*sign]*3
        assert np.array_equal(turning_area(E, P, step, sign, 6), area)
        assert np.array_equal(turning_area(E, P, step, sign, 6*p), p*area)
        print("turn", turn, "ticks", state[2], "mod 12", state[2] % 12,
              "first step", step, "vertices", path,
              "readings", readings(p, state[1]), "area", area.tolist())


def example(E, Q):
    P = E.mul(4, Q)
    for length in (0, 1, 2, 3, 100, 3+E.p*E.order, 2**256-1):
        R, f = advance(E, P, Q, length)
        residue = duration_residue(E, P, Q, R, f)
        assert residue == length % E.p
        print("length", length, "end", R, "series", f[1:], "readings",
              readings(E.p, f), "duration mod p", residue)

    q = [lift(E, E.mul(i, Q)) for i in range(10)]
    for indices in ((1, 2, 3, 4), (1, 2, 4), (1, 3, 4)):
        _, a = arc([q[i] for i in indices])
        print(indices, "path minus chord", a.tolist(), "area", (a+pair(q[1], q[4])).tolist())

    # Compare ((iQ + Q) + Q) and (iQ + (Q + Q)) using raw edge readings.
    def defect(i):
        return (pair(q[i], q[i+1]) + pair(q[i+1], q[i+2])
                - pair(q[1], q[2]) - pair(q[i], q[i+2]))

    det = Matrix([defect(i).tolist() for i in range(2, 8)]).det()
    print("first defect", defect(1).tolist(), "determinant for 2..7", det, "mod p", det % E.p)
    assert det == -376862720 and det % E.p == 65
    turning_example(E, Q)


def check_lines(E, pts):
    p, n = E.p, len(pts)
    index = {P: i for i, P in enumerate(pts)}
    sums = np.empty((n, n), dtype=int)
    h = np.empty((n, n, 6), dtype=np.int64)
    for i, P in enumerate(pts):
        for j, Q in enumerate(pts):
            R = E.add(P, Q)
            sums[i, j] = index[R]
            f = line(E, P, Q, R)
            h[i, j] = readings(p, f)
            expected = tuple((r-a-b) % p for r, a, b in
                             zip(potential(E, R), potential(E, P), potential(E, Q)))
            assert tuple(h[i, j]) == (chord.slope(E, P, Q), *expected)
            if Q is not None:
                assert duration_residue(E, P, Q, R, f) == 1
    # Logarithmic differentiation is an invertible change of coordinates here.
    for i in range(n):
        assert np.array_equal(sums[sums[i]], sums[i, sums])
        delta = h[i, :, None, :] + h[sums[i]] - h - h[i, sums]
        assert not (delta % p).any()
    print("model", p, E.b, "pairs", n*n, "associative triples", n**3)


def check_walks(E, pts):
    Q, n, p = pts[1], len(pts), E.p
    # Independently replay each ordinary edge, including crossings of O.
    for i, P in enumerate(pts):
        f = ONE
        for length in range(2*n+1):
            j = (i+length) % n
            R = pts[j]
            assert advance(E, P, Q, length) == (R, f)
            assert duration_residue(E, P, Q, R, f) == length % p
            f = product(p, f, line(E, R, Q, pts[(j+1) % n]))

    P = pts[4]
    # Change the common orientation as in note 102. Degree k has weight k.
    d = 37
    model = Curve.j0(p, E.b*pow(d, 6, p) % p)

    def full(A):
        return (chord.zeta(E, A), *potential(E, A))

    for length in (3, n-4, n, 100, 3+n*p, 2**256-1, 2**256+1):
        R, f = advance(E, P, Q, length)
        assert R == E.add(P, E.mul(length, Q))
        assert readings(p, f) == tuple((r-a-length*b) % p
                                       for r, a, b in zip(full(R), full(P), full(Q)))
        assert advance(model, scale(p, d, P), scale(p, d, Q), length) == (
            scale(p, d, R), transport(p, d, f))
    assert advance(E, P, Q, 3) == advance(E, P, Q, 3+n*p)
    print("replayed walks", n*(2*n+1), "long and rescaled checks passed")


def check_turns(E, pts):
    p, Q = E.p, pts[1]
    ticks = range(-2, 4)
    join = partial(compose, E)
    for k in ticks:
        u = unit(E, k)
        for P in pts:
            R, f, frame = P, ONE, 1
            area = np.zeros(6, dtype=object)
            for length in range(13):
                assert turning_walk(E, P, Q, k, length) == (R, f, k*length)
                if u != 1:
                    assert np.array_equal(turning_area(E, P, Q, k, length), area)
                A = R
                R, f = merge(E, (R, f), (scale(p, frame, Q), ONE))
                area += pair(lift(E, A), lift(E, R))
                frame = frame*u % p
        for v in ticks:
            for w in ticks:
                a, b, c = (turning_walk(E, None, Q, r, j) for j, r in
                           ((2, k), (3, v), (5, w)))
                assert join(join(a, b), c) == join(a, join(b, c))
    turns = 2**256-1
    assert turning_walk(E, pts[4], Q, 1, 6*turns) == (
        pts[4], (1, 0, 0, 0, 0, 0, 8*turns % p), 6*turns)
    assert np.array_equal(turning_area(E, pts[4], Q, 1, 6*turns),
                          turns*turning_area(E, pts[4], Q, 1, 6))
    print("turning walks", len(pts)*len(ticks)*13, "mixed frame triples", len(ticks)**3)


def check_geometry(E, pts):
    n = len(pts)
    q = [lift(E, P) for P in pts]
    x = volume.coords(q)
    edges = volume.area.edge_table(x, True)
    assert not (edges % 2).any()
    edges = edges // 2
    for i in range(n):
        path = [q[(i+j) % n] for j in range(5)]
        d, a = arc(path)
        assert d == path[-1]-path[0]
        assert np.array_equal(2*(a+pair(path[0], path[-1])), volume.signature(volume.coords(path)))
        assert np.array_equal(arc(path[::-1])[1], -a)
        for k in range(len(path)):
            e, b = join_arcs(arc(path[:k+1]), arc(path[k:]))
            assert d == e and np.array_equal(a, b)

    # Object arrays ensure Python integer arithmetic even for huge winding counts.
    unit = 1, edges[0].astype(object)
    two = 2, edges[1].astype(object)
    for left, right, mid in ((unit, two, 2), (two, unit, 3)):
        t, f = join_profiles(left, right)
        assert t == 3
        assert np.array_equal(f[1], pair(q[1], q[mid])+pair(q[mid], q[4]))
    assert not np.array_equal(join_profiles(unit, two)[1], join_profiles(two, unit)[1])
    period = unit[1].sum(axis=0)
    for length in (1, 3, 97, 100, 2**256-1):
        turns, remainder = divmod(length, n)
        t, f = repeat(join_profiles, unit, length)
        assert t == remainder
        direct = sum((np.roll(unit[1], -j, axis=0) for j in range(t)), np.tile(turns*period, (n, 1)))
        assert np.array_equal(f, direct)
    ranks = [rank([np.roll(v, k) for k in range(n)], 1009) for v in edges[0].T]
    assert ranks == [n]*6
    print("period", period.tolist(), "shift ranks mod 1009", ranks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true", help="skip all cycle tables and sweeps")
    args = parser.parse_args()
    curve, step = Curve.j0(79, 3), (25, 67)
    example(curve, step)
    if not args.example:
        for field, coeff in ((7, 3), (13, 4), (13, 1)):
            control = Curve.j0(field, coeff)
            check_lines(control, [None] + control.all_points())
        cycle = volume.area.cycle(curve, step)
        check_lines(curve, cycle)
        check_walks(curve, cycle)
        check_turns(curve, cycle)
        check_geometry(curve, cycle)
