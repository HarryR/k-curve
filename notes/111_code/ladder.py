"""Run python3 -Werror -m notes.111_code.ladder [--example]."""
from argparse import ArgumentParser
from importlib import import_module
from itertools import product

from sympy import factorint

from draft import CompanionPair, Curve, Eis, PairMotion, W

previous = import_module("notes.110_code.paired")
R, S = previous.R, previous.S


def motions(pair, mark):
    D = PairMotion(pair, Eis(2))
    T = PairMotion(pair, offset=mark)
    U = PairMotion(pair, W)
    B = PairMotion(pair, previous.H).power(98)
    return D, T, U, B


def trace(state, *rounds):
    """Include the initial reading and one reading after each round."""
    project = rounds[0].pair.project
    readings = [project(state)]
    for action in rounds:
        state = action(state)
        readings.append(project(state))
    return tuple(readings)


def example(pair):
    D, T, U, B = motions(pair, (R, S))
    print("Second component of each projected reading")
    print("Y          start  2Y+S   double  add S  rotate before adding S")
    for Y in [(38, 13), (69, 84)]:
        X = R, Y
        ordinary = trace(X, T*D, D, T)
        rotated = trace(X, T*D, D, T*U)
        print(f"{Y!s:10}", *(f"{v[1]:5}" for v in (*ordinary, rotated[-1])))
    print("Delay before adding the original mark to the two states of note 110")
    for j in (0, 1, 11, 12, 13, 14):
        step = T*D.power(j)
        print(j, *(pair.project(step(A((R, S)))) for A in (B, D)))
    loop = (T*B).power(3)*(T*D).power(-3)
    print("After the loop:", (R, S), "->", loop((R, S)), "offset", loop.offset)


def check_pair(pair, mark):
    D, T, U, B = motions(pair, mark)
    E, F = pair.curve, pair.companion
    first = T*D
    schedules = {
        "00": (D, D), "10": (first, D), "11": (first, first),
        "1 then H^98 and add": (first, T*B),
        "1 then rotated double and add": (first, T*U*D),
        "101": (first, D, first), "111": (first, first, first),
    }
    labels = {name: set() for name in schedules}
    # A rotation of both the point and the mark is just a change of frame.
    moving = PairMotion(pair, offset=U(mark))*U*D
    for X in product([None, *E.all_points()], [None, *F.all_points()]):
        P, Y = X
        assert pair.project(X) == (previous.encode(E, P)[0], previous.encode(F, Y)[0])
        assert U(X) == (E.phi(P), F.phi(F.phi(Y)))
        assert pair.project(moving(X)) == pair.project(first(X))
        for name, rounds in schedules.items():
            labels[name].add(trace(X, *rounds))
    counts = {name: len(values) for name, values in labels.items()}
    assert tuple(counts.values()) == (17*14, 87*69, 95*77, 95*79, 97*79, 97*79, 97*79)
    for name, count in counts.items():
        print(f"{name}: {count} distinct paired traces")
    a, b = (R, (38, 13)), (R, (69, 84))
    assert trace(a, first, first) == trace(b, first, first)
    assert [trace(X, first, T*U*D)[-1][1] for X in (a, b)] == [46, 88]
    X, Y = B(mark), D(mark)
    delays = []
    for j in range(39):
        assert pair.project(X) == pair.project(Y)
        if pair.project(T(X)) == pair.project(T(Y)):
            delays.append(j)
        X, Y = D(X), D(Y)
    assert delays == [11, 12, 13]
    print("Delays hiding the original orientation after translation:", delays)


def check_multiplier(E, mark, ratios):
    """Check the criterion for every nonzero second multiplier on one curve."""
    q = E.order
    forbidden = {r.numerator*pow(r.denominator, -1, q) % q for r in ratios}
    c = [previous.encode(E, E.mul(i, mark))[0] for i in range(q)]
    for b in range(1, q):
        labels = {(c[i], c[(2*i+1) % q], c[(b*(2*i+1)+1) % q]) for i in range(q)}
        assert (len(labels) < q) == (b == q-1 or -b % q in forbidden)
    roots = (E.glv_lambda(), pow(E.glv_lambda(), 2, q))
    bad = [u for u in roots if -2*u % q in forbidden]
    assert bad == {31: [5], 43: [36]}.get(q, [])
    assert (-4) % q not in forbidden
    print(f"order {q}: checked {q-1} multipliers, exceptional cubic roots {bad}")


def check_orders():
    ratios = previous.check_translates()
    exceptions = set()
    for r in ratios:
        a, b = r.numerator, r.denominator
        norm = (a+2*b*W).norm()
        assert norm == a*a-2*a*b+4*b*b
        exceptions.update(k for k in factorint(norm) if k > 19)
        assert 0 < 4*b+a <= 19
    assert exceptions == {31, 43}
    for p, b, mark in [(79, 3, R), (97, 5, S), (67, 2, (2, 12)), (73, 13, (4, 2)),
                       (31, 3, (1, 2)), (43, 7, (2, 12))]:
        check_multiplier(Curve.toy(p, b), mark, ratios)


def check_small_pair():
    pair = CompanionPair(Curve.toy(31, 3), Curve.toy(43, 7), (2, 12))
    mark = pair.encode((1, 2), 1)
    D, T, U, _ = motions(pair, mark)
    pi = pair.curve.pi
    both_forward = PairMotion(pair, pi*W+(1-pi)*W.conj())
    assert pair.multipliers(both_forward.linear) == (6, 25)
    states = list(product([None, *pair.curve.all_points()], [None, *pair.companion.all_points()]))
    for rotation in (U, U.inverse(), both_forward):
        first, second = T*D, T*rotation*D
        count = len({trace(X, first, second) for X in states})
        assert (count == len(states)) == (rotation == both_forward)
        print("31/43 rotations", pair.multipliers(rotation.linear), "traces", count)


def check_composition(pair, mark):
    D, T, U, B = motions(pair, mark)
    identity = PairMotion(pair)
    assert D*T == T*T*D
    assert (T*U)*D == T*(U*D)
    assert (T*D*D*T*D)(mark) == pair.add(pair.act(Eis(8), mark), pair.act(Eis(5), mark))
    for action in [D, T, U, B, T*U*D]:
        assert action.power(0) == identity
        assert action.power(-5)*action.power(5) == identity
        X = mark
        for i in range(10):
            assert action.power(i)(mark) == X
            X = action(X)
    assert B.power(3) == D.power(3)
    assert (T*B).power(3) != (T*D).power(3)
    assert (T*B).power(3).offset == pair.encode(pair.curve.mul(7, R), 45)
    assert (T*D).power(3).offset == pair.encode(pair.curve.mul(7, R), 7)
    loop = (T*B).power(3)*(T*D).power(-3)
    assert loop == PairMotion(pair, offset=pair.encode(None, 38))
    assert loop.power(79) == identity
    for invalid in [lambda: PairMotion(pair, pair.curve.pi).inverse(),
                    lambda: PairMotion(pair, offset=(None, (0, 0))),
                    lambda: D * PairMotion(CompanionPair(pair.curve, pair.companion, S))]:
        try:
            invalid()
        except ValueError:
            continue
        raise AssertionError("invalid motion accepted")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    pair = CompanionPair(Curve.toy(79, 3), Curve.toy(97, 5), S)
    if parser.parse_args().example:
        example(pair)
    else:
        check_composition(pair, (R, S))
        check_orders()
        check_small_pair()
        check_pair(pair, (R, S))
