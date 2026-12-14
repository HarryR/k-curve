"""Run python3 -Werror -m notes.206_code.swap."""
from draft import Eis, EisensteinCover, SeededWalk


def conjugate(turns, sign=1):
    s, t, u = turns
    assert (s-t) % 1 == u
    return (sign*u) % 1, (-sign*t) % 1, (sign*s) % 1


def check(C):
    S = C.swapped()
    assert S.pi == -C.rho.conj() and S.rho == -C.pi.conj()
    assert S.period == C.period.conj()
    assert S.marks == C.marks[::-1]
    T = S.swapped()
    assert (T.pi, T.period, T.marks) == (C.pi, C.period, C.marks)
    assert (T.pair.curve.b, T.pair.companion.b) == (C.pair.curve.b, C.pair.companion.b)
    for tick in range(C.modulus):
        z = C.join(tick, tick)
        w = z.conj()
        k, a = C.labels(z)
        assert S.labels(w) == (a, k)
        assert S.scalar_tick(a, k) == tick
        assert S.points(w) == C.points(z)[::-1]
        d, x, y = C.phases(z)
        assert S.phases(w) == (conjugate(d), conjugate(y, -1), conjugate(x, -1))
        assert (S.join(a, k)-w) % S.period == Eis(0)
    print(C.period, 'to', S.period, C.modulus, 'paired states verified')


if __name__ == '__main__':
    check(EisensteinCover.from_primes(13, 7))
    C = SeededWalk(3).cover
    check(C)
    z = Eis(26, 44)
    assert C.points(z) == ((25, 67), (86, 56))
    assert C.swapped().points(z.conj()) == ((86, 56), (25, 67))
