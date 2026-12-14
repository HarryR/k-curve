"""Paired scalar decompositions. Run python3 -Werror -m notes.141_code.scalars."""
from collections import Counter, defaultdict
from math import gcd, lcm

from sympy import n_order

from draft import Eis, EisensteinCover, K1Phase, SeededWalk, W
from draft.eisenstein import UNITS, ZERO
from draft.k1_phase import FACTORS

H = Eis(6, 3)


def check_symmetries(c, h, D):
    """Read the two projectors from the half-period involution."""
    C = c.modulus
    assert D % 6 == 0
    assert pow(h, D//3, C) in (c.scalar_tick(*c.labels(W)),
                               c.scalar_tick(*c.labels(W**2)))
    half = pow(h, D//2, C)
    outer, inner = c.scalar_tick(1, 0), c.scalar_tick(0, 1)
    assert (outer + inner) % C == 1 and outer*inner % C == 0
    minus = (1-half)*pow(2, -1, C) % C
    plus = (1+half)*pow(2, -1, C) % C
    assert {minus, plus} == {outer, inner}
    return 'outer' if minus == outer else 'inner'


def check_tick(c, t):
    E, F = c.pair.curve, c.pair.companion
    G, S = c.marks
    N, p = E.order, E.p
    b = c.scalar_parts(t)
    k, a = b.labels
    assert b.tick == t % c.modulus == c.scalar_tick(k, a)
    assert b.labels == (t % N, t % p) == c.labels(b.common)
    assert b.outer == Eis(*E.glv_reduce(k))
    assert b.inner.conj() == Eis(*F.glv_reduce(a))
    assert b.common == Eis(t) % c.period == c.join(k, a)
    assert b.carry.norm() <= 1
    assert c.pi*b.outer - c.rho*b.inner == b.common + c.period*b.carry
    assert c.points(b.common) == (E.mul(k, G), F.mul(a, S))
    # Integer wrap counts measured from the canonical common tick.
    w, v = b.tick // N, b.tick // p
    assert a-k == N*w - p*v
    assert w == (a-k)*pow(N-p, -1, p) % p
    assert v == (a-k)*pow(N-p, -1, N) % N
    return b


def compare_cycles(c):
    """Exhaust both toy cycles using integer comparisons for the hexagon."""
    E = c.pair.curve
    N, p, C = E.order, E.p, c.modulus
    h = c.scalar_tick(*c.labels(H))
    M, T = int(n_order(h, N)), int(n_order(h, p))
    D = lcm(M, T)
    assert (M, T, gcd(M, T)) == (N-1, (p-1)//2, 3)
    assert n_order(p, N) == (N-1)//6
    assert D == (N-1)*(p-1)//6
    assert c.labels(c.pi) == (1, 0) and c.labels(-c.rho) == (0, 1)
    assert check_symmetries(c, h, D) == 'outer'

    # Scale r/rho and s/pi by C before taking their difference.
    outer = [(Eis(k) % c.rho)*c.rho.conj()*p for k in range(N)]
    inner = [(Eis(a) % c.pi)*c.pi.conj()*N for a in range(p)]

    def carry(k, a):
        x = outer[k].a - inner[a].a
        y = outer[k].b - inner[a].b
        # Tr((x+y*w)*conj(u)) for u in UNITS, in the library's order.
        scores = (2*x-y, 2*y-x, -x-y, y-2*x, x-2*y, x+y)
        best = max(scores)
        assert best != C
        return ZERO if best < C else UNITS[scores.index(best)]

    for t in (-1, 0, 1, p, N, C, C+1, c.scalar_tick(1, 0), c.scalar_tick(0, 1)):
        b = check_tick(c, t)
        assert b.carry == carry(*b.labels)
    grid = Counter(carry(k, a) for k in range(N) for a in range(p))
    assert sum(grid.values()) == C and len({grid[u] for u in UNITS}) == 1
    by_outer = defaultdict(Counter)
    t = 1
    for j in range(D):
        k, a = t % N, t % p
        q = carry(k, a)
        by_outer[k][q] += 1
        if j < 10 or j in (M+1, M+4, D-1) or j % 4096 == 0:
            b = check_tick(c, t)
            assert q == b.carry and b.common == pow(H, j, c.period)
        t = t*h % C
        assert (t == 1) == (j == D-1)
    assert len(by_outer) == M
    assert all(sum(row.values()) == (p-1)//6 and len(row) <= 4
               for row in by_outer.values())
    orbit = sum(by_outer.values(), Counter())
    for triangle in (UNITS[:3], UNITS[3:]):
        assert len({orbit[u] for u in triangle}) == 1
    print(f'N={N}, p={p}, bits={(C-1).bit_length()}, h={h}, D={D}')
    print('  grid', grid, 'orbit', orbit)
    print('  carry counts per outer label', Counter(map(len, by_outer.values())))
    print('  at H^4', by_outer[pow(h, 4, N)])
    for j in (4, 4+M):
        b = c.scalar_parts(pow(h, j, C))
        print('  step', j, b, c.points(b.common))


def named_widths():
    for name in FACTORS:
        phase = K1Phase(name)
        E = phase.curve
        base = EisensteinCover.from_pi(E.pi)
        c = EisensteinCover.from_pi(E.pi, constants=(E.b, base.pair.companion.b),
                                    marks=(phase.walk.start, base.marks[1]))
        assert phase.modulus == c.modulus
        flipped = check_symmetries(c, phase.multiplier, phase.walk.period)
        for t in (0, -1, phase.multiplier, phase.advance(1, 54)):
            b = check_tick(c, t)
            assert phase.join(*b.labels) == b.tick and phase.address(t) == b.common
        sizes = (E.order, E.p, c.modulus, phase.walk.period)
        print(name, 'bits (outer, inner, common, H exponent)',
              tuple((s-1).bit_length() for s in sizes), 'half-period flips', flipped)


if __name__ == '__main__':
    compare_cycles(SeededWalk(3).cover)
    compare_cycles(EisensteinCover.from_primes(1483, 1447))
    named_widths()
