"""Check local denominator orders for the two CM maps in Note 73."""
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from draft import Curve, Eis
from draft.eisenstein import ONE, TAU, ZERO, eis_gcd

TWO = Eis(2)


def valuation(value, prime):
    if value == ZERO:
        raise ValueError("zero has infinite valuation")
    exponent = 0
    while prime.divides(value):
        value = value / prime
        exponent += 1
    return exponent


def advance(a, c, b, move):
    if move == "tau":
        f, g = a**3 + 4*b*c**3, TAU**2 * a**2 * c
    elif move == "double":
        f, g = a**4 - 8*b*a*c**3, 4*c*(a**3 + b*c**3)
    else:
        raise ValueError(move)
    common = eis_gcd(f, g)
    return f / common, g / common, common


def check_fractions():
    small = [Eis(i, j) for i, j in product(range(-2, 3), repeat=2)]
    cases = 0
    for a, c in product(small, repeat=2):
        if a == ZERO or c == ZERO or eis_gcd(a, c).norm() != 1:
            continue
        for b, move in product((3, 7, Eis(2, 1)), ("tau", "double")):
            f, g, common = advance(a, c, b, move)
            if move == "tau" and b == 3:
                expected = ONE
                for prime in (TWO, TAU):
                    if prime.divides(a):
                        expected *= prime**2
                    assert not prime.divides(f)
                assert expected.norm() == common.norm() and expected.divides(common)
            for prime in (TAU, TWO):
                if prime.divides(c):
                    delta = 2 * valuation(TAU if move == "tau" else TWO, prime)
                    assert valuation(g, prime) == valuation(c, prime) + delta
            cases += 1
    return cases


def check_signed_words():
    curve = Curve.toy(127, 3)
    seed = (1, 2)
    # Enter both pole neighborhoods before allowing either move.
    point = curve.tau(curve.add(seed, seed))
    a, c, _ = advance(ONE, ONE, 3, "double")
    a, c, _ = advance(a, c, 3, "tau")
    initial = [valuation(c, prime) for prime in (TAU, TWO)]
    assert min(initial) > 0
    for length in range(4):
        for word in product(("tau", "double"), repeat=length):
            u, v, q = a, c, point
            for move in word:
                u, v, _ = advance(u, v, 3, move)
                if move == "tau":
                    omega_q = curve.phi(q)
                    q = curve.add(q, (omega_q[0], -omega_q[1] % curve.p))
                else:
                    q = curve.add(q, q)
                assert q[0] * curve.ev(v) % curve.p == curve.ev(u)
            assert valuation(v, TAU) == initial[0] + 2*word.count("tau")
            assert valuation(v, TWO) == initial[1] + 2*word.count("double")
    # On the reduction a complete cycle closes, while exact pole depth grows.
    q = curve.tau(seed)
    period = 1
    while q != seed:
        q = curve.tau(q)
        period += 1
        assert period <= curve.order
    return initial, period


if __name__ == "__main__":
    print("primitive fraction and map checks", check_fractions())
    initial, period = check_signed_words()
    print("initial local denominator orders", initial, "signed reduction period", period)
