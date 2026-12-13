"""Run python3 -Werror -m notes.110_code.paired [--example]."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from importlib import import_module
from itertools import permutations
from math import gcd

from draft import CompanionPair, Curve, Eis, TangentWalk, W
from draft.eisenstein import ONE, UNITS

encode = import_module("notes.101_code.tangent").encode
H = Eis(6, 3)
R, S = (50, 5), (1, 43)


def example(pair):
    E, F = pair.curve, pair.companion
    start = pair.encode(R, 1)
    print("action   P          Y          (c,d) on E  (c,d) on F")
    for label, step, n in [("I", H, 0), ("H", H, 1), ("H^2", H, 2),
                           ("H^96", H, 96), ("H^98", H, 98), ("D", Eis(2), 1)]:
        P, Y = pair.act(step, start, n)
        print(f"{label:8} {P!s:10} {Y!s:10} {encode(E, P)!s:11} {encode(F, Y)}")
    print("c on F at successive returns to R:")
    print([encode(F, pair.act(H, start, 96*j)[1])[0] for j in range(13)])
    for label, state in [("H^98", pair.act(H, start, 98)), ("D", pair.add(start, start))]:
        P, Y = pair.add(state, start)
        print(label, "+ start:", P, Y, "projected", (encode(E, P)[0], encode(F, Y)[0]))


def cm(E, step, P):
    """Independent coordinate evaluation using the actual CM rotation."""
    return E.add(E.mul(step.a, P), E.mul(step.b, E.phi(P)))


def check_walk(pair, start, step, expected):
    E, F = pair.curve, pair.companion
    w = TangentWalk(E, start, step=step)
    reverse = TangentWalk(F, pair.generator, step=step.conj())
    assert pair.multipliers(step) == (w.scalar, w.multiplier)
    assert (reverse.scalar, reverse.multiplier) == (w.multiplier, w.scalar)
    assert pair.multipliers(E.pi) == (1, 0)
    assert pair.multipliers(1-E.pi) == (0, 1)
    origin = pair.encode(start, 1)
    state = origin
    fibers = defaultdict(set)
    for i in range(w.period):
        v, u = w.at(i), reverse.at(i)
        assert state == pair.encode(v.point, v.coefficient) == (E.mul(u.coefficient, start), u.point)
        assert state == pair.act(step, origin, i-w.period)
        P, Y = state
        assert pair.add(pair.act(E.pi, state), pair.act(1-E.pi, state)) == state
        assert pair.add(state, origin) == pair.encode(E.add(P, start), v.coefficient+1)
        fibers[P].add(encode(F, Y)[0])
        state = cm(E, step, P), cm(F, step.conj(), Y)
    readings = w.lifts // gcd(w.lifts, 6)
    assert state == origin and len(fibers) == w.point_period
    assert {len(values) for values in fibers.values()} == {readings}
    assert (w.point_period, w.tangent_period, w.lifts, readings) == expected
    print(f"{E.p} -> {F.p}: periods {w.point_period}, {w.tangent_period}, "
          f"{w.lifts} visits, {readings} projected companion values per point")


def check_product(pair):
    """Enumerate six disjoint cycles from the six orientations over R."""
    E, F = pair.curve, pair.companion
    seen = set()
    for sign in (1, -1):
        Y = F.mul(sign, S)
        for _ in range(3):
            origin = state = R, Y
            projections = Counter()
            for _ in range(1248):
                assert state not in seen
                seen.add(state)
                P, Q = state
                projections[encode(E, P)[0], encode(F, Q)[0]] += 1
                doubled = pair.add(state, state)
                A, B = pair.act(H, state, 98)
                assert doubled == (A, F.phi(B))
                assert pair.act(H, state, 294) == (E.mul(8, P), F.mul(8, Q))
                assert pair.act(H, state, 208) == (E.mul(-1, E.phi(P)), F.phi(F.phi(Q)))
                assert pair.act(H, state, 960) == pair.act(Eis(2), state, 48)
                state = pair.act(H, state)
            assert state == origin
            assert len(projections) == 208 and set(projections.values()) == {6}
            Y = F.phi(Y)
    assert seen == {(P, Q) for P in E.all_points() for Q in F.all_points()}
    print(f"{len(seen)} affine pairs, six cycles, 208 projected pairs per cycle")


def check_translates():
    """Compute all exceptional third offsets over the Eisenstein integers."""
    ratios = set()
    for u, v, w in permutations([z for z in UNITS if z != ONE], 3):
        a, b = (u-w)*(v-1), (u-v)*(w-1)
        z = a*b.conj()
        assert z.b == 0
        ratios.add(Fraction(z.a, b.norm()))
    assert len(ratios) == 15
    assert all(0 < 5*r.denominator-r.numerator <= 19 for r in ratios)
    return ratios


def check_readings(E, S, ratios):
    """Test the three readings, including the identity and all exceptional offsets."""
    n = E.order
    forbidden = {r.numerator*pow(r.denominator, -1, n) % n for r in ratios}
    points = [None, *E.all_points()]
    c = {P: encode(E, P)[0] for P in points}
    first_two = {P: (c[P], c[E.add(P, S)]) for P in points}
    for t in range(2, n):
        T = E.mul(t, S)
        labels = {(first_two[P], c[E.add(P, T)]) for P in points}
        assert (len(labels) < n) == (t in forbidden)
    assert 5 not in forbidden
    print(f"order {n}: {len(set(c.values()))}, {len(set(first_two.values()))}, {n} "
          "distinct labels with offsets 0, then 1, then 5")


def check():
    E, F = Curve.toy(79, 3), Curve.toy(97, 5)
    pair = CompanionPair(E, F, S)
    check_walk(pair, R, H, (96, 39, 13, 13))
    check_walk(CompanionPair(F, E, R), S, H.conj(), (39, 96, 32, 16))
    A, B = Curve.toy(67, 2), Curve.toy(73, 13)
    check_walk(CompanionPair(A, B, (4, 2)), (2, 12), H, (24, 66, 11, 11))
    check_product(pair)
    ratios = check_translates()
    for curve, generator in [(E, R), (F, S), (A, (2, 12)), (B, (4, 2))]:
        check_readings(curve, generator, ratios)
    start = R, S
    a, b = pair.act(H, start, 98), pair.add(start, start)
    assert a[0] == b[0] and F.phi(a[1]) == b[1]
    assert [encode(F, pair.add(x, start)[1])[0] for x in (a, b)] == [88, 46]
    assert pair.encode(None, 0) == (None, None)
    assert pair.encode(None, -1) == (None, F.mul(-1, S))
    assert pair.act(W, (None, S)) == (None, F.phi(F.phi(S)))
    for invalid in [lambda: CompanionPair(E, B, (4, 2)),
                    lambda: CompanionPair(E, F, None),
                    lambda: CompanionPair(E, F, (0, 0)),
                    lambda: pair.act(E.pi, (R, S), -1)]:
        try:
            invalid()
        except ValueError:
            continue
        raise AssertionError("invalid data accepted")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    if parser.parse_args().example:
        example(CompanionPair(Curve.toy(79, 3), Curve.toy(97, 5), S))
    else:
        check()
