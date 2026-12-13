"""Exhaustive carry and set-difference controls for balanced cubic digit blocks."""
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from draft import Curve, Eis
from draft.eisenstein import ONE, TAU, UNITS, W, ZERO

DIGITS = (-1, 0, 1)


def step(carry, unit, digit):
    value = carry + unit * digit
    output = (value.a + value.b + 1) % 3 - 1
    return (value - output) / TAU


def advance(counts, unit):
    result = Counter()
    for carry, count in counts.items():
        for digit in DIGITS:
            result[step(carry, unit, digit)] += count
    return result


def build_next(block, place):
    return {point + digit * place for point in block for digit in DIGITS}


def exit_count(points, displacement):
    return sum(point + displacement not in points for point in points)


def check_states():
    # Modulo sign these are the three nonzero types reached by adding one.
    a, b, c = ONE, 2 + W, 1 + W
    for start, expected in ((a, [ZERO, ZERO, b]), (b, [c, c, c]), (c, [-a, c, c])):
        assert Counter(step(start, ONE, d) for d in DIGITS) == Counter(expected)
        for d in DIGITS:
            assert step(-start, ONE, -d) == -step(start, ONE, d)
    assert all(step(ZERO, ONE, d) == ZERO for d in DIGITS)

    # Cubic rotation has a different carry graph despite the same digit tree.
    states = {ZERO, *UNITS}
    for carry in states:
        successors = [step(carry, W, d) for d in DIGITS]
        assert set(successors) <= states and successors.count(ZERO) == 1


def check_blocks():
    translation, rotation = Counter({ONE: 1}), Counter({ZERO: 1})
    block, place = {ZERO}, ONE
    sizes = []
    seed_sets = ({ZERO}, {ZERO, ONE, 1+W}, set(UNITS))
    for depth in range(9):
        size = len(block)
        assert size == 3**depth
        exits = exit_count(block, ONE)
        sizes.append(exits)
        assert exits == size - translation[ZERO]
        if depth >= 3:
            assert exits == 2*sizes[-2] + 3*sizes[-4]
        rotate_exits = sum(W*z not in block for z in block)
        assert rotate_exits == size - rotation[ZERO]
        if depth:
            assert 3*rotate_exits == 2*size
        for seeds in seed_sets:
            family = {z + place*s for z in block for s in seeds}
            predicted = sum(count * exit_count(seeds, carry)
                            for carry, count in translation.items())
            assert len(family) == size * len(seeds)
            assert exit_count(family, ONE) == predicted
        transverse = {TAU*z for z in block}
        assert exit_count(transverse, ONE) == size
        assert exit_count(transverse, TAU) == exits
        print(f'depth={depth}, area={size}, aligned exits={exits}, '
              f'cubic rotation exits={rotate_exits}, transverse sibling exits={size}')
        if depth < 8:
            block = build_next(block, place)
            place *= TAU
            translation = advance(translation, ONE)
            rotation = advance(rotation, W)


def check_public(p):
    curve = Curve.j0(p, 3)
    n = curve.order
    # Generate public sets through actual CM maps and point translations.
    generator = (1, 2)
    points, lifted = {None}, {ZERO}
    place_point, place = generator, ONE
    for depth in range(6):
        projected = {curve.mul(curve.scalar_ev(z), generator) for z in lifted}
        assert projected == points
        public_exits = sum(curve.add(q, generator) not in points for q in points)
        lifted_exits = exit_count(lifted, ONE)
        assert public_exits <= lifted_exits
        public_union = points | {curve.add(q, generator) for q in points}
        lifted_union = lifted | {z+ONE for z in lifted}
        if len(public_union) == len(lifted_union):
            assert public_exits == lifted_exits
        transverse = {curve.tau(q) for q in points}
        sibling_exits = sum(curve.add(q, generator) not in transverse for q in transverse)
        print(f'n={n}, depth={depth}, public area={len(points)}, '
              f'aligned exits={public_exits}, transverse sibling exits={sibling_exits}')
        negative = place_point[0], -place_point[1] % p
        points = {curve.add(q,d) for q in points for d in (None, place_point, negative)}
        place_point = curve.tau(place_point)
        lifted = build_next(lifted, place)
        place *= TAU


if __name__ == '__main__':
    check_states()
    check_blocks()
    for prime in (127, 1051):
        check_public(prime)
