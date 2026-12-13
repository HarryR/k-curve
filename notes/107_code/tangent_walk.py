"""Run python3 -Werror -m notes.107_code.tangent_walk [--example]."""
from argparse import ArgumentParser
from collections import defaultdict
from importlib import import_module
from math import lcm

from draft import Curve

orbits = import_module("notes.105_code.orbits")


def vector(E, P, a):
    """Tangent vector with dx/(2y) = a on the marked affine chart."""
    x, y = P
    return (2*y*a % E.p, 3*x*x*a % E.p)


def affine_add(E, left, right):
    """Differentiate the affine addition formulas, on the branches used here.

    A tangent branch is for two identical varying points. The general case
    of distinct jets with the same base or a vertical line is outside this test.
    """
    P, (u, v) = left
    Q, (w, z) = right
    x, y = P
    X, Y = Q
    p = E.p
    if left == right:
        num, den = 3*x*x, 2*y
        dn, dd = 6*x*u, 2*v
    else:
        num, den = Y-y, X-x
        dn, dd = z-v, w-u
    if not den % p:
        raise ValueError("outside the affine test branches")
    inv = pow(den, -1, p)
    slope = num*inv % p
    ds = (dn-slope*dd)*inv % p
    R = E.add(P, Q)
    dx = (2*slope*ds-u-w) % p
    dy = (ds*(x-R[0])+slope*(u-dx)-v) % p
    return R, (dx, dy)


def double(E, jet):
    return affine_add(E, jet, jet)


def via_cm(E, jet):
    """Evaluate H = 3(1-phi^2) on coordinates and their first variations."""
    (x, y), (u, v) = jet
    b2 = E.beta**2 % E.p
    other = ((b2*x % E.p, -y % E.p), (b2*u % E.p, -v % E.p))
    delta = affine_add(E, jet, other)
    return affine_add(E, double(E, delta), delta)


def via_fourteen(E, jet):
    two = double(E, jet)
    four = double(E, two)
    six = affine_add(E, four, two)
    return affine_add(E, double(E, four), six)


def example(E, R):
    jet = R, vector(E, R, 1)
    for name, result in (("H", via_cm(E, jet)), ("[14]", via_fourteen(E, jet)),
                         ("H^2", via_cm(E, via_cm(E, jet))), ("[2]", double(E, jet))):
        print(name, result)
    for n in (0, 1, 2, 5, 16, 48, 96, 192, 624, 1248):
        X = E.mul(pow(14, n, E.order), R)
        a = pow(13, n, E.p)
        print(n, X, "c,d", orbits.tangent.encode(E, X), "a", a, "vector", vector(E, X, a))


def verify(E, R):
    p = E.p
    h = 3*(1-E.beta**2) % p
    assert (E.order, E.beta, h) == (97, 55, 13)
    checked = 0
    for P in E.all_points():
        Q = orbits.half_step(E, P)
        D = E.add(P, P)
        for a in range(p):
            jet = P, vector(E, P, a)
            H = via_cm(E, jet)
            assert H == (Q, vector(E, Q, h*a))
            assert via_fourteen(E, jet) == (Q, vector(E, Q, 14*a))
            assert via_cm(E, H) == (D, vector(E, D, 11*a))
            assert double(E, jet) == (D, vector(E, D, 2*a))
            checked += 1
    print("affine points and tangent scalars checked", checked)

    # A fixed translation carries zero variation in the second argument.
    # Varying the step too gives the differential of the two-input group law.
    T = (25, 67)
    count = 0
    for P in E.all_points():
        if P[0] == T[0]:
            continue  # the secant formula is singular at these two inputs
        Q = E.add(P, T)
        for a, b in ((1, 0), (0, 1), (13, 4)):
            result = affine_add(E, (P, vector(E, P, a)), (T, vector(E, T, b)))
            assert result == (Q, vector(E, Q, a+b))
            count += 1
    print("translation and step variations checked", count)

    periods = {"c": 16, "x": 48, "P": 96, "a": 39, "jet": 1248}
    seen = {name: defaultdict(list) for name in periods}
    start = R, vector(E, R, 1)
    jet = start
    for n in range(lcm(96, 39)):
        P, velocity = jet
        a = pow(h, n, p)
        assert P == E.mul(pow(14, n, E.order), R)
        assert velocity == vector(E, P, a)
        x, y = P
        dx, dy = velocity
        assert (2*y*dy-3*x*x*dx) % p == 0
        c, d = orbits.tangent.encode(E, P)
        assert orbits.tangent.decode(E, (c, d)) == P
        values = {"c": c, "x": x, "P": P, "a": a, "jet": jet}
        for name, reading in values.items():
            seen[name][reading].append(n)
        jet = via_cm(E, jet)
    assert jet == start
    for name, period in periods.items():
        assert len(seen[name]) == period
        for positions in seen[name].values():
            assert positions == list(range(positions[0], 1248, period))
        print(name, "period", period, "visits per value", 1248//period)
    assert pow(13, 96, p) == 10 and pow(10, 13, p) == 1


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true", help="selected returns only")
    args = parser.parse_args()
    curve = Curve.j0(79, 3)
    initial = (50, 5)
    example(curve, initial)
    if not args.example:
        verify(curve, initial)
