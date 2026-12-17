"""Affine-only permutation checks on the matched toy pairs. No nearest-transfer oracle."""
from collections import Counter
from random import Random

from draft.cm_transfer import CMTransfer, _root
from .matched import PAIRS, matched_cover


def orbit(E, P):
    if P is None:
        return {None}
    x, y = P
    return {(x*r % E.p, s) for r in (1, E.beta, E.beta**2 % E.p)
            for s in (y, -y % E.p)}


def orbit_key(E, P):
    return None if P is None else pow(P[0], 3, E.p)


def compare(E, mark, expected, actual):
    """Corrections in the expected frame after any relative signed CM rotation."""
    moves = orbit(E, mark) | {None}
    key = orbit_key(E, actual)
    return {D for D in moves if orbit_key(E, E.add(expected, E.mul(-1, D))) == key}


def affine_sample(E, rng):
    while True:
        x = rng.randrange(E.p)
        y = _root(E, x**3 + E.b)
        if y is not None:
            return x, (y if rng.randrange(2) else -y % E.p)


def check(name):
    C = matched_cover(name)
    E, F = C.pair.curve, C.pair.companion
    A, B = C.marks
    forward, reverse = CMTransfer(C.pair), CMTransfer(C.pair, reverse=True)

    def test(P, R):
        total = E.add(P, R)
        raw = F.add(forward.encode(P)[0], forward.encode(R)[0])
        direct = forward.encode(total)[0]
        back = reverse.encode(raw)[0]
        return compare(F, B, direct, raw), compare(E, A, total, back)

    # Exact counterexample with public points alone.
    witness = test(A, A)
    print(name, 'A+A:', witness)
    assert witness == (set(), set())
    rng = Random(238)
    starts = set()
    while len(starts) < 512:
        starts.add(affine_sample(E, rng))
    # Compare reduced test with all independent turns, restoring the expected frame.
    for curve, mark in ((E, A), (F, B)):
        for _ in range(8):
            X = affine_sample(curve, rng)
            for D in orbit(curve, mark) | {None}:
                Y = curve.add(X, D)
                options = compare(curve, mark, Y, X)
                assert D in options
                # Every joint rotation is a bijection of the correction alphabet.
                for turn in range(3):
                    for sign in (1, -1):
                        def rotate(P):
                            if P is None:
                                return None
                            x, y = P
                            return x*pow(curve.beta, turn, curve.p) % curve.p, sign*y % curve.p
                        diffs = {curve.add(rotate(Y), curve.mul(-1, Z)) for Z in orbit(curve, X)}
                        assert diffs & (orbit(curve, mark) | {None}) == {rotate(d) for d in options}
    for op in ('double', 'increment', 'add'):
        count = Counter()
        for P in sorted(starts):
            R = P if op == 'double' else A if op == 'increment' else affine_sample(E, rng)
            left, right = test(P, R)
            count[len(left), len(right)] += 1
        print(' ', op, dict(count))


if __name__ == '__main__':
    for name in PAIRS:
        check(name)
