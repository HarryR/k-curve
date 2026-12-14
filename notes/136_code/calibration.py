"""Signed position and loop counts. Run python3 -m notes.136_code.calibration."""
from fractions import Fraction
from math import gcd

from draft import K1Phase
from draft.k1_phase import FACTORS

# name: first H crossing, addition loop power reaching the same subgroup,
# projected period, strides of the addition loop, slot and return relative to W_H
CASES = {
    "secp192k1": (41, 3, 77, (17, 69, 72)),
    "secp256k1": (54, 2, 94087, (55367, 81260, 73190)),
}


def turn_change(k, loop, start):
    """Exact first-turn change in [-1/2, 1/2), including wraparound."""
    diff = k.angle(loop*start)-k.angle(start)
    return (Fraction(diff, k.modulus) + Fraction(1, 2)) % 1 - Fraction(1, 2)


def check(name):
    k = K1Phase(name)
    E, w, C = k.curve, k.walk, k.modulus
    p, m = E.p, w.lifts
    j, power, d, strides = CASES[name]
    n = k.first_integer_crossing()
    H = k.scalar_loop(j)
    A = pow(k.addition_loop(n-1, 1), power, C)
    slot = k.join(1, pow(w.multiplier, w.common, p))
    visit = k.advance(1, w.point_period)
    assert visit == pow(slot, w.stride, C)
    assert A != H and A*H % C != 1
    for invalid in (k.join(1, 0), k.join(2, 1)):
        try:
            k.loop_turn_change(invalid, 1)
        except ValueError:
            continue
        raise AssertionError("accepted a non-loop")

    # The first angular displacement has denominator p for a pure inner change.
    # Both the original common angle and the frequency formula must agree.
    ratio = (A-1)*pow(H-1, -1, p) % p
    print(name)
    for label, loop in (("H loop", H), ("addition loop power", A),
                        ("slot", slot), ("return", visit)):
        assert loop % E.order == 1 and pow(loop, m, C) == 1
        assert all(pow(loop, m//r, C) != 1 for r in set(FACTORS[name][1]) if m % r == 0)
        first = turn_change(k, loop, 1)
        second = turn_change(k, loop, loop)
        assert first != second and (second-loop*first) % 1 == 0
        print(f"  {label}: first {float(first):+.12g}, second {float(second):+.12g}")
        for t in (0, 1, k.join(0, 1), k.join(13, 1), k.join(17, 3), k.advance(1, 12345)):
            assert k.from_angle(k.angle(t)) == t
            assert k.angle(loop*t) == loop*k.angle(t) % C
            jump = turn_change(k, loop, t)
            assert jump == k.loop_turn_change(loop, t % p)
            assert (turn_change(k, A, t) - ratio*turn_change(k, H, t)) % 1 == 0

    # Check the cyclic quotient by exact powering, independent of angular rounding.
    assert m % d == 0
    base = pow(H, m//d, C)
    assert pow(base, d, C) == 1
    assert all(pow(base, d//r, C) != 1 for r in set(FACTORS[name][1]) if d % r == 0)
    for loop, stride in zip((A, slot, visit), strides):
        assert gcd(stride, d) == 1
        assert pow(loop, m//d, C) == pow(base, stride, C)
    assert strides[1]*w.stride % d == strides[2]
    print("  projected strides relative to H", strides, "mod", d)


if __name__ == "__main__":
    for name in CASES:
        check(name)
