"""Run python3 -Werror -m notes.210_code.orders from the repository root."""
from collections import Counter
from math import prod
from unittest.mock import patch

from sympy import isprime

from draft import (CompanionPair, Curve, EisensteinCover, OrderFactors,
                   ScalarField, SeededWalk, SexticTour, TangentWalk, j0_order)
from draft.curve import CURVES
from draft.k1_phase import FACTORS


def verify(cover):
    E, F = cover.pair.curve, cover.pair.companion
    A, B = cover.marks
    p, q = E.p, E.order
    assert (F.p, F.order) == (q, p)
    assert (j0_order(p, E.b), j0_order(q, F.b)) == (q, p)
    assert E.on_curve(A) and F.on_curve(B)
    assert E.mul(q, A) is None and F.mul(p, B) is None
    assert cover.points(cover.join(1, 1)) == (A, B)
    f = cover.order_factors
    assert f == cover.pair.order_factors == E.order_factors == OrderFactors(p, q)
    rev = cover.swapped().order_factors
    assert rev == F.order_factors == OrderFactors(q, p)
    assert (rev.p_minus, rev.p_plus) == (f.q_minus, f.q_plus)
    assert (rev.q_minus, rev.q_plus) == (f.p_minus, f.p_plus)
    for n, powers in ((p-1, f.p_minus), (p+1, f.p_plus),
                      (q-1, f.q_minus), (q+1, f.q_plus)):
        assert all(isprime(r) and e > 0 for r, e in powers.items())
        assert prod(r**e for r, e in powers.items()) == n
    assert ScalarField.from_curve(E).factors == f.q_minus
    assert ScalarField.from_curve(F).factors == f.p_minus
    assert SexticTour.for_step(E, 2) == SexticTour.for_step(E, 2, f.q_minus)
    assert SexticTour.for_step(F, 2) == SexticTour.for_step(F, 2, f.p_minus)
    walk = TangentWalk(E, A, point_factors=f.q_minus, field_factors=f.p_minus)
    assert TangentWalk(E, A).period == walk.period
    return f


if __name__ == '__main__':
    toy = verify(SeededWalk(3).cover)
    assert toy.p_minus == {2: 1, 3: 1, 13: 1} and toy.p_plus == {2: 4, 5: 1}
    assert toy.q_minus == {2: 5, 3: 1} and toy.q_plus == {2: 1, 7: 2}
    toy.p_plus.clear()
    assert toy.p_plus == {2: 4, 5: 1}
    assert len(CURVES) == 4
    with patch('sympy.factorint', side_effect=AssertionError('missing factor table')):
        for name in CURVES:
            E = Curve.named(name)
            C = EisensteinCover.named(name)
            ref = EisensteinCover.from_pi(E.pi)
            assert C.pair.curve.generator().xy() == C.marks[0] == E.generator().xy()
            assert C.swapped().pair.companion.generator().xy() == C.marks[0]
            assert C.pair.companion.b == ref.pair.companion.b
            assert C.marks[1] == ref.marks[1] == CompanionPair.named(name).generator
            f = verify(C)
            assert f == E.order_factors
            assert tuple(map(Counter, FACTORS[name])) == (f.q_minus, f.p_minus)
            print(name, 'exponents of 2 in p-1, p+1, q-1, q+1:',
                  f.p_minus[2], f.p_plus[2], f.q_minus[2], f.q_plus[2])
