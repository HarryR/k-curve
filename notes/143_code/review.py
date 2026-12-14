"""Check the map in notes 123–142. Run python3 -Werror -m notes.143_code.review."""
from collections import Counter
from math import log2
from unittest.mock import patch

from draft import CoverPointMap, Curve, Eis, EisensteinCover, SeededWalk
from draft.eisenstein import UNITS
from draft.k1_phase import FACTORS


def periods(c):
    """Small and large refer to group orders, independently of orientation."""
    return sorted((c.rho, c.pi), key=Eis.norm)


def margin(A, B):
    """Positive for strict inclusion of the entire smaller hexagon."""
    z = A*B.conj()
    support = max(abs(z.a), abs(z.b), abs(z.a-z.b))
    # Independently check the six vertices against all six supporting lines.
    assert 3*support == max((z*(2+Eis(0, 1))*u*v.conj()).trace()
                            for u in UNITS for v in UNITS)
    return B.norm() - support


def toy(c, mutual):
    """Use actual affine inputs in both directions, with the small-curve index."""
    m = CoverPointMap(c)
    A, B = periods(c)
    s, l = A.norm(), B.norm()
    assert 4*l < 9*s
    if margin(A, B) >= 0:
        assert mutual == s
    print(f'{s}/{l}  containment margin {margin(A, B)}')
    for i, (send, back) in enumerate(((m.to_inner, m.to_outer), (m.to_outer, m.to_inner))):
        curves = c.pair.curve, c.pair.companion
        E, F = curves[i], curves[1-i]
        images = Counter()
        plain = 0
        P = None
        for _ in range(E.order):
            hit = send(P)
            images[hit.point] += 1
            plain += back(hit.point).point == P
            restored = back(hit.point, shift=hit.return_shift)
            assert restored.point == P and restored.address == hit.address
            P = E.add(P, c.marks[i])
        assert P is None and plain == mutual
        sizes = Counter(images.values())
        sizes[0] = F.order - len(images)
        assert max(sizes) <= 2
        if mutual == s:
            expected = Counter({1: s, 0: l-s}) if E.order == s else Counter({1: 2*s-l, 2: l-s})
            assert sizes == expected
        print(f'  {E.order} -> {F.order}  plain {plain}, shifted {E.order},',
              'targets with 0/1/2 preimages', tuple(sizes[i] for i in range(3)))


def visits():
    walk = SeededWalk(3)
    c = walk.cover
    m = CoverPointMap(c)
    hits = []
    for j in (1, 97):
        z = walk.address(j)
        P, Y = c.points(z)
        near = m.to_inner(P)
        assert m.to_outer(near.point).point == (41, 6)
        assert m.to_outer(near.point, shift=near.return_shift).point == P == (25, 67)
        actual = m.to_inner(P, shift=z.round_div(c.rho))
        assert actual.address == m.join(P, Y) == z and actual.point == Y
        assert m.to_outer(Y, shift=actual.return_shift).address == z
        state = c.split(z)
        assert c.address(state) == z and c.address(state.centered()) == near.address
        hits.append((near, Y))
        print('  step', j, 'paired', Y, 'nearest', near.point, 'offset', state.offset)
    assert hits[0][0] == hits[1][0] and hits[0][1] != hits[1][1]


def named(name):
    E = Curve.named(name)
    base = EisensteinCover.from_pi(E.pi)
    c = EisensteinCover.from_pi(E.pi, constants=(E.b, base.pair.companion.b),
                                marks=(E.generator().xy(), base.marks[1]))
    A, B = periods(c)
    s, l = A.norm(), B.norm()
    assert margin(A, B) > 0 and 4*l < 9*s
    m = CoverPointMap(c, indexed=False)
    send, back = (m.to_inner, m.to_outer) if A == c.rho else (m.to_outer, m.to_inner)
    i = int(A == c.pi)
    # Construct two distinct large-side points with the same small image.
    u = next(u for u in UNITS if Eis(2).divides(A-u))
    z = (A-u)/2
    assert z % B == z and (z-A) % B == z-A
    assert c.points(z)[1-i] != c.points(z-A)[1-i]
    with patch.object(m._outer, '_scan', side_effect=AssertionError('outer scan')), \
         patch.object(m._inner, '_scan', side_effect=AssertionError('inner scan')):
        first, second = back(z), back(z-A)
        assert first.point == second.point and first.return_shift != second.return_shift
        small = first.address % A
        assert small == second.address % A
        for hit, original in ((first, z), (second, z-A)):
            assert send(small, shift=hit.return_shift).point == c.points(original)[1-i]
        for r in (Eis(0), Eis(1), small, pow(Eis(6, 3), 54, A)):
            hit = send(r)
            assert hit.address == r and hit.return_shift == Eis(0)
            assert back(hit.address).point == c.points(r)[i]
    print(name, 'small side', ('outer', 'inner')[i], 'margin', margin(A, B),
          'double targets', l-s, 'log2 missed fraction', round(log2((l-s)/l), 3))


if __name__ == '__main__':
    visits()
    toy(SeededWalk(3).cover, 79)
    toy(EisensteinCover.from_primes(1483, 1447), 1447)
    toy(EisensteinCover.from_pi(Eis(9, 29)), 655)
    for curve_name in FACTORS:
        named(curve_name)
