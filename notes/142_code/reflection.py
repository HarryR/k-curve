"""Reflected translations on a marked cover. Run python3 -Werror -m notes.142_code.reflection."""
from array import array
from collections import Counter, defaultdict, deque
from math import lcm

from sympy import n_order

from draft import Eis, EisensteinCover, K1Phase, SeededWalk, W
from draft.k1_phase import FACTORS

H = Eis(6, 3)


def half_signs(c, h, M, T):
    """Predict the action at half a joint period from the two component orders."""
    D = lcm(M, T)
    assert D % 2 == 0
    N, p = c.pair.curve.order, c.pair.curve.p
    u, v = (M & -M).bit_length()-1, (T & -T).bit_length()-1
    signs = (-1 if u >= v else 1, -1 if v >= u else 1)
    half = pow(h, D//2, c.modulus)
    assert half == c.scalar_tick(*signs)
    assert half % N == signs[0] % N and half % p == signs[1] % p
    assert ((D//M) % 2 == 0) == (signs == (1, -1))
    return (u, v), signs


def check_route(c, k, a):
    E = c.pair.curve
    N, p = E.order, E.p
    route = c.shortest_route(k, a)
    x, y = route.lifts
    m, n = route.direct, route.reflected
    b = c.scalar_parts(c.scalar_tick(k, a))
    assert (x % N, y % p) == b.labels
    assert route.length == max(abs(x), abs(y))
    raw = m + n*c.reflection
    assert raw == c.pi*x - c.rho*y
    # Account for every lattice period removed in the three reductions.
    u, v = (x-b.outer)/c.rho, (y-b.inner)/c.pi
    assert raw == b.common + c.period*(b.carry + u - v)
    assert c.points(raw) == c.points(b.common)
    assert c.reachable_lifts(k, route.length) >= 1
    assert c.shortest_route(k+N, a-p) == route
    return route


def geometry(c):
    E = c.pair.curve
    N, p = E.order, E.p
    R, L = c.reflection, c.period
    A, B = (p+N)//2, (p-N)//2
    assert c.labels(R) == (1, p-1)
    assert R**2 == 1 + 4*L and R.trace() == 2*(p-N)
    assert A-B*R == -L and -B+A*R == L*R.conj()
    assert A*A-B*B == c.modulus
    assert c.scalar_tick(1, -1) == A*pow(B, -1, c.modulus) % c.modulus
    assert c.points(R) == (c.marks[0], c.pair.companion.mul(-1, c.marks[1]))
    # Independent half-period control: simultaneous negation has no mixed sign.
    assert half_signs(c, -1, 2, 2)[1] == (-1, -1)
    for k, a in ((0, 0), (1, 1), (1, -1), (-1, 0), (0, 1),
                 (N//2, p//2), c.labels(H), c.labels(H**4)):
        check_route(c, k, a)
    gap = check_route(c, 0, N)
    assert gap.lifts == (0, N-p) and gap.length == abs(N-p)
    assert c.reachable_lifts(0, 0) == 1
    try:
        c.reachable_lifts(0, -1)
    except ValueError:
        pass
    else:
        raise AssertionError("negative radius accepted")


def exhaustive(c):
    """Independent graph distances by BFS in scalar ticks, on toys only."""
    E = c.pair.curve
    N, p, C = E.order, E.p, c.modulus
    reflected = c.scalar_tick(1, -1)
    edges = (1, -1, reflected, -reflected)
    distances = array('i', [-1])*C
    distances[0] = 0
    queue = deque([0])
    while queue:
        t = queue.popleft()
        for step in edges:
            s = (t+step) % C
            if distances[s] < 0:
                distances[s] = distances[t]+1
                queue.append(s)

    diameter = max(distances)
    assert diameter == max(min(N, p), max(N, p)//2)
    for k in range(N):
        shells = [0]*(diameter+1)
        for t in range(k, C, N):
            d = distances[t]
            assert c.shortest_route(k, t % p).length == d
            shells[d] += 1
        total = 0
        for radius, count in enumerate(shells):
            total += count
            assert c.reachable_lifts(k, radius) == total
        assert total == p
    print(f'  {C} shortest distances, {N*(diameter+1)} ball counts, diameter {diameter}')
    return distances


def shells_on_orbit(c, step, distances):
    """Count all visits on the selected orbit, grouped by outer site and length."""
    N, p = c.pair.curve.order, c.pair.curve.p
    x, y = c.labels(step)
    h = c.scalar_tick(x, y)
    M, T = int(n_order(x, N)), int(n_order(y, p))
    D = lcm(M, T)
    signs = half_signs(c, h, M, T)
    rows = defaultdict(Counter)
    t = 1
    for _ in range(D):
        rows[t % N][distances[t]] += 1
        t = t*h % c.modulus
    assert t == 1 and len(rows) == M
    middle = 0
    for k, row in rows.items():
        assert sum(row.values()) == D//M
        for d, count in row.items():
            if d not in (k, N-k):
                assert count == (2 if D//M % 2 == 0 else 1)
                middle += count
    print(' ', step, signs, 'away from the two boundary lengths', middle, 'of', D)
    return rows


def toy(c):
    N, p = c.pair.curve.order, c.pair.curve.p
    geometry(c)
    print(f'N={N}, p={p}')
    distances = exhaustive(c)
    rows = shells_on_orbit(c, H, distances)
    conjugate = shells_on_orbit(c, H.conj(), distances)
    assert H.conj() == -W*H

    def folded(rows):
        return {k: rows.get(k, Counter()) + rows.get(N-k, Counter())
                for k in range(1, N//2+1)}

    assert folded(rows) == folded(conjugate)
    h = c.scalar_tick(*c.labels(H))
    M = int(n_order(h, N))
    t = pow(h, 4, c.modulus)
    k = t % N
    for j in (4, 4+M):
        tick = pow(h, j, c.modulus)
        route = check_route(c, k, tick % p)
        print('  step', j, route, 'length', route.length)
    counts = rows[k]
    print('  at outer', k, 'H returns by distance', len(counts), 'distinct, range',
          (min(counts), max(counts)), 'most frequent', counts.most_common(3))


def named(name):
    phase = K1Phase(name)
    E = phase.curve
    base = EisensteinCover.from_pi(E.pi)
    c = EisensteinCover.from_pi(E.pi, constants=(E.b, base.pair.companion.b),
                                marks=(phase.walk.start, base.marks[1]))
    geometry(c)
    for q in (phase, K1Phase(name, conjugate=True)):
        w = q.walk
        print(name, q.step, half_signs(c, q.multiplier, w.point_period, w.tangent_period))
        for j in (4, 4+w.point_period, w.period//2):
            check_route(c, *q.labels(q.advance(1, j)))


if __name__ == '__main__':
    toy(SeededWalk(3).cover)
    toy(EisensteinCover.from_primes(1483, 1447))
    for curve_name in FACTORS:
        named(curve_name)
