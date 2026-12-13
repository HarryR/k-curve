"""Two covers of the tetrahedral action. Run python3 -m notes.89_code.covers."""
from collections import Counter
from itertools import product

from draft import Curve, HURWITZ_UNITS, ChordChart, ChordMotion
from draft.eisenstein import ONE, W, UNITS
from draft.hurwitz import HW

E = Curve.toy(13, 1)
p = E.p
points = [None] + E.all_points()
torsion = [P for P in points if E.add(P, P) is None]
chart = ChordChart.at(E, (0, 1))
identity = (1, 0, 0, 1)


def mul(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return tuple(x % p for x in (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h))


def project(M, x):
    a, b, c, d = M
    u, v = (a, c) if x is None else (a*x+b, c*x+d)
    return None if v % p == 0 else u*pow(v, -1, p) % p


def matrix(T, unit):
    # Normalize the fractional linear action X -> e + 3e^2/(X-e).
    if T is None:
        translate = identity
    else:
        e = T[0]
        scale = pow(e*(1+2*E.beta), -1, p)  # (1+2*beta)^2 = -3
        translate = tuple(x*scale % p for x in (e, 2*e*e, 1, -e))
    rotation = (E.ev(unit.conj()), 0, 0, E.ev(unit))
    return mul(translate, rotation)


def element_orders(G, times, one):
    counts = Counter()
    for g in G:
        x = one
        for n in range(1, len(G)+1):
            x = times(x, g)
            assert x in G
            if x == one:
                counts[n] += 1
                break
        else:
            raise AssertionError("no order")
    assert all(times(g,h) in G for g,h in product(G, repeat=2))
    return counts


def check():
    assert len(torsion) == 4
    matrices, motions = set(), set()
    perms = Counter()
    for T, unit in product(torsion, UNITS):
        M = matrix(T, unit)
        g = ChordMotion(chart, unit, T)
        matrices.add(M)
        motions.add(g)
        a,b,c,d = M
        assert (a*d-b*c) % p == 1
        for U in points:
            V = g(U)
            assert project(M, None if U is None else U[0]) == (None if V is None else V[0])
        perms[tuple(torsion.index(g(U)) for U in torsion)] += 1
        if T is not None and unit in (ONE, -ONE):
            assert mul(M,M) == (p-1, 0, 0, p-1)
            assert g*g == ChordMotion(chart)
    assert len(perms) == 12 and set(perms.values()) == {2}
    assert len(matrices) == len(motions) == 24
    # Map the actual Hamilton basis into SL2, checking the entire product table.
    R = matrix(None, W)
    I = matrix((4, 0), ONE)
    J = mul(mul(mul(R, R), I), R)
    K = mul(I, J)
    def rho(q):
        return tuple((q.r2*a + q.i2*b + q.j2*c + q.k2*d)*pow(2, -1, p) % p
                     for a,b,c,d in zip(identity, I, J, K))
    assert rho(HW) == R and {rho(q) for q in HURWITZ_UNITS} == matrices
    assert all(rho(q*r) == mul(rho(q),rho(r)) for q,r in product(HURWITZ_UNITS, repeat=2))
    times = lambda g,h: g*h
    orders = element_orders(matrices, mul, identity)
    assert orders == element_orders(set(HURWITZ_UNITS), times, HURWITZ_UNITS[0])
    curve_orders = element_orders(motions, times, ChordMotion(chart))
    assert orders[4] == 6 and curve_orders[4] == 0
    print("branch permutations:", len(perms))
    print("SL2 lifts and Hurwitz units:", dict(sorted(orders.items())))
    print("curve lifts:", dict(sorted(curve_orders.items())))


if __name__ == "__main__":
    check()
