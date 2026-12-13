"""Run python3 -Werror -m notes.109_code.visits [--example]."""
from argparse import ArgumentParser
from fractions import Fraction
from importlib import import_module

from draft import Curve, Eis, TangentWalk


def example(w):
    print("periods", w.point_period, w.tangent_period, w.period,
          "lifts", w.lifts, "stride", w.stride)
    print("visit   steps   phase   slot   tangent   vector")
    for j in range(w.lifts):
        n = j*w.point_period
        v = w.at(n)
        print(f"{j:5} {n:7} {v.tangent_phase:7} {v.slot:6} {v.coefficient:9}   {v.vector}")
    first = w.from_phases(0, 18)
    assert w.at(96) == w.at_slot(0, 6) == first
    assert first.visit == 1 and first.vector == (21, 29)
    assert w.tag(0, first.point, first.vector) == 10


def check(w):
    """Exhaust a toy walk using actual point addition for every CM step."""
    E = w.curve
    P = w.start
    a = w.initial
    seen = set()
    tags = {}
    for n in range(w.period):
        v = w.at(n)
        assert (v.point, v.coefficient) == (P, a)
        assert w.coefficient(P, v.vector) == a
        assert v == w.from_phases(v.point_phase, v.tangent_phase)
        assert v == w.at_slot(v.point_phase, v.slot)
        assert v == w.at(n-w.period)
        assert v.turns == (Fraction(n, w.point_period) % 1, Fraction(n, w.tangent_period) % 1)
        assert (v.turns[1]-Fraction(v.point_phase, w.tangent_period)) % 1 == Fraction(v.slot, w.lifts)
        tag = w.tag(v.point_phase, P, v.vector)
        assert tag == (pow(w.multiplier, v.visit*w.point_period, E.p) if a else 1)
        tags.setdefault(P, set()).add(tag)
        seen.add((P, a))
        P = E.mul(w.scalar, P)
        a = a*w.multiplier % E.p
    assert len(seen) == w.period and (P, a) == (w.start, w.initial)
    assert len(tags) == w.point_period and all(len(values) == w.lifts for values in tags.values())
    print("verified", E.p, E.b, w.scalar, "joint period", w.period, "lifts", w.lifts)


def reject(f, *args, **kwargs):
    try:
        f(*args, **kwargs)
    except ValueError:
        return
    raise AssertionError("invalid observation accepted")


def checks(w):
    check(w)
    E, P = w.curve, w.start
    check(TangentWalk(E, P, step=Eis(2), initial=7))
    check(TangentWalk(E, P, step=Eis(1)))
    zero = TangentWalk(E, P, initial=0)
    check(zero)
    reject(zero.tag, 0, P, w.at(0).vector)
    reject(w.tag, 0, P, (0, 0))
    reject(w.tag, 0, P, (1, 1))
    reject(w.coefficient, None, (0, 0))
    reject(w.tag, 0, P, (20, 69))  # a=2 is tangent but outside the marked orbit
    reject(w.tag, 1, P, w.at(0).vector)
    reject(w.from_phases, 0, 1)
    reject(w.at_slot, 0, w.lifts)
    reject(TangentWalk, E, P, point_factors=(2, 3))
    reject(TangentWalk, E, P, step=Eis(E.order))
    reject(TangentWalk, E, P, step=Eis(E.p))
    reject(TangentWalk, E, None)

    # A curve with a shorter point orbit and a different number of lifts.
    other = Curve.toy(67, 2)
    second = TangentWalk(other, other.all_points()[0])
    assert (second.point_period, second.tangent_period, second.lifts) == (24, 66, 11)
    check(second)

    # The phase arithmetic never enumerates the full-size fiber.
    scale = import_module("notes.108_code.scale")
    curve = Curve.named("secp256k1")
    big = TangentWalk(curve, curve.generator(), point_factors=scale.GROUP, field_factors=scale.FIELD)
    assert big.lifts == (curve.p-1)//6
    for n in (0, 1, big.point_period, big.period-1, big.period, -1):
        v = big.at(n)
        assert big.from_phases(v.point_phase, v.tangent_phase) == v
        assert big.at_slot(v.point_phase, v.slot) == v
        assert big.tag(v.point_phase, v.point, v.vector) == pow(big.multiplier, v.visit*big.point_period, curve.p)
    print("full-size forward samples passed, slot count bits", big.lifts.bit_length())


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true", help="only print the marked cross-section")
    args = parser.parse_args()
    marked = TangentWalk(Curve.toy(79, 3), (50, 5))
    example(marked)
    if not args.example:
        checks(marked)
