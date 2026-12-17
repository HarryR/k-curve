"""Point-valued defects for public affine inputs on the matched toys of note 238."""
from collections import Counter
from math import gcd
from random import Random

from sympy import n_order

from draft.cm_transfer import CMTransfer
from .compare import affine_sample
from .matched import PAIRS, matched_cover
from .transfer_laws import subtract


def check(name):
    cover = matched_cover(name)
    E, F = cover.pair.curve, cover.pair.companion
    A, B = cover.marks
    q, p = E.order, F.order
    codec = CMTransfer(cover.pair)

    def T(P):
        return codec.encode(P)[0]

    M = T(A)
    assert M is not None and E.mul(q, A) is None and F.mul(p, M) is None
    drift = F.mul(-q, M)
    assert drift is not None and F.mul(p, drift) is None
    # The public mark's image need not be the companion's chosen generator.
    offset = subtract(F, M, B)
    a_period = int(n_order(2, q))
    b_period = int(n_order(2, p))
    step = pow(2, a_period, p)
    repeats = b_period // gcd(a_period, b_period)
    assert int(n_order(step, p)) == repeats
    rng = Random(238)
    starts = [None, A, E.mul(-1, A)] + [affine_sample(E, rng) for _ in range(128)]
    counts = Counter()
    for P in starts:
        X, Y, W = P, T(P), None
        scale, shift = 1, 0
        for a, b in [(2, 0), (1, 1), (1, -1), (-1, 0), (2, 1), (3, -2)]:
            # Apply the same integer coefficients to independent registers.
            X1 = E.add(E.mul(a, X), E.mul(b, A))
            Y1 = F.add(F.mul(a, Y), F.mul(b, M))
            local = subtract(F, T(X1), F.add(F.mul(a, T(X)), F.mul(b, M)))
            W = F.add(F.mul(a, W), local)
            assert W == subtract(F, T(X1), Y1)
            scale, shift = a*scale, a*shift+b
            assert X1 == E.add(E.mul(scale, P), E.mul(shift, A))
            assert Y1 == F.add(F.mul(scale, T(P)), F.mul(shift, M))
            X, Y = X1, Y1
            counts['updates'] += 1
        # Jump over a full source lap, with no table or walk through q starts.
        Xlap = E.add(X, E.mul(q, A))
        Ylap = F.add(Y, F.mul(q, M))
        assert Xlap == X and subtract(F, T(Xlap), Ylap) == F.add(W, drift)
        assert subtract(F, T(X), F.add(Y, F.mul(p*q, M))) == W
        # One source doubling period, using a single input and no label.
        assert E.mul(pow(2, a_period, q), P) == P
        T0 = T(P)
        assert (T0 is None) == (P is None)
        assert subtract(F, T0, F.mul(step, T0)) == F.mul(1-step, T0)
        assert F.mul(pow(step, repeats, p), T0) == T0
        # Increment by B in place of T(A) adds exactly the known offset.
        next_image = T(E.add(P, A))
        canonical = subtract(F, next_image, F.add(T(P), B))
        natural = subtract(F, next_image, F.add(T(P), M))
        assert canonical == F.add(natural, offset)
        # The two paths to 2(P+A) have equal accumulated discrepancy.
        twice = E.add(P, P)
        inc = E.add(P, A)
        double_defect = subtract(F, T(twice), F.add(T(P), T(P)))
        after_inc = subtract(F, T(E.add(inc, inc)), F.add(T(inc), T(inc)))
        left = F.add(F.add(natural, natural), after_inc)
        right = double_defect
        for _ in range(2):
            nxt = E.add(twice, A)
            right = F.add(right, subtract(F, T(nxt), F.add(T(twice), M)))
            twice = nxt
        assert left == right
    print(name, 'q,p', q, p, 'T(A)', M, 'T(A)-B', offset,
          'lap drift', drift, 'doubling witnesses at fixed phase', repeats, 'updates', counts['updates'])


if __name__ == '__main__':
    for name in PAIRS:
        check(name)
