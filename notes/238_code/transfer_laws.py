"""Compare actual affine discrepancies with nearest carries on matched toys."""
from collections import Counter
from random import Random

from draft import Eis
from draft.cm_transfer import CMTransfer
from draft.eisenstein import UNITS, ZERO, ONE, W
from .matched import PAIRS, matched_cover


def subtract(E, left, right):
    return E.add(left, E.mul(-1, right))


def direction(E, mark, delta, companion=False):
    """Classify an already supplied discrepancy. None means outside the seven."""
    if delta is None:
        return ZERO
    x, y = delta
    a, b = mark
    if x**3 % E.p != a**3 % E.p or (y != b and y != E.p-b):
        return None
    beta = pow(E.beta, 2 if companion else 1, E.p)
    if x == a:
        turn = ONE
    elif x == a*beta % E.p:
        turn = W
    else:
        turn = W*W
    return turn if y == b else -turn


def measure(pair, P, R):
    """Point inputs only. Keep the original tagged encoding and check the sum."""
    E, F = pair.curve, pair.companion
    forward = CMTransfer(pair)
    reverse = CMTransfer(pair, reverse=True)
    U, V = forward.encode(P)[0], forward.encode(R)[0]
    raw = F.add(U, V)
    total = E.add(P, R)
    ideal, tag = forward.encode(total)
    correction = subtract(F, ideal, raw)
    assert forward.decode(F.add(raw, correction), tag) == total
    # This encoder in the opposite direction is not the tagged inverse.
    back = reverse.encode(raw)[0]
    discrepancy = subtract(E, total, back)
    return correction, discrepancy


def check(name):
    C = matched_cover(name)
    E, F = C.pair.curve, C.pair.companion
    A, B = C.marks
    for unit in (ZERO, *UNITS):
        left, right = C.points(unit)
        assert direction(E, A, left) == unit
        assert direction(F, B, right, companion=True) == unit
    rng = Random(238)
    starts = rng.sample(range(2, E.order), 512)
    print(name, 'p q', E.p, F.p, 'A B', A, B)
    d_f, d_h = measure(C.pair, A, A)
    print('  mark doubling: forward correction, return discrepancy', d_f, d_h)
    assert direction(F, B, d_f, companion=True) is None
    assert direction(E, A, d_h) is None
    assert C.to_inner(Eis(1)).point == B and C.to_outer(Eis(2)).point == E.add(A, A)
    for op in ('double', 'increment', 'add'):
        totals = Counter()
        for i in starts:
            other = rng.randrange(1, E.order)
            j = {'double': i, 'increment': 1, 'add': other}[op]
            P, R = E.mul(i, A), E.mul(j, A)
            forward, back = measure(C.pair, P, R)
            # Privileged ground truth only. The two centerings have different periods.
            z, w = C.to_inner(Eis(i)), C.to_inner(Eis(j))
            s = z.address + w.address
            moved = F.add(z.point, w.point)
            direct = C.to_inner(s)
            returned = C.to_outer(s)
            assert C.points(returned.address)[1] == moved
            f = (s-direct.address)/C.rho
            h = (s-returned.address)/C.pi
            assert direction(F, B, subtract(F, direct.point, moved), companion=True) == f
            assert direction(E, A, subtract(E, E.add(P, R), returned.point)) == h
            left = direction(F, B, forward, companion=True)
            right = direction(E, A, back)
            totals['forward in seven'] += left is not None
            totals['return in seven'] += right is not None
            totals['forward exact'] += left is not None and left == f
            totals['return exact'] += right is not None and right == h
            totals['different carries'] += f != h
            totals['return nonzero'] += h != ZERO
        print(' ', op, dict(totals))


if __name__ == '__main__':
    for name in PAIRS:
        check(name)
