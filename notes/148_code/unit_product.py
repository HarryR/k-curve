"""Run python3 -Werror -m notes.148_code.unit_product."""
from importlib import import_module

from draft import SeededWalk, EisensteinCover

orbit = import_module("notes.147_code.affine_phase")


def check(cover):
    E, G = cover.pair.curve, cover.marks[0]
    p, q, beta, lam = E.p, E.order, E.beta, E.glv_lambda()
    L = (q-1)//6
    h = (6+3*lam) % q
    units = {s*pow(lam, j, q) % q: (s % p, pow(beta, j, p))
             for s in (1, -1) for j in range(3)}
    rows = []
    P, k = G, 1
    for _ in range(q-1):
        assert P == E.mul(k, G)
        x, y = P
        rows.append((x, y, -2*y*pow(x, -2, p) % p, k))
        P, k = orbit.advance(E, P), k*h % q
    assert len({r[3] for r in rows}) == q-1 and P == G
    ratios = [1, 1, 1]
    ref = orbit.product(E, G)
    seen = set()
    for i, row in enumerate(rows):
        s, rotation = units[pow(row[3], L, q)]
        assert ratios == [rotation, s, s*rotation % p]
        seen.add(ratios[2])
        if i in (0, 1, 2, L, q-2):
            assert orbit.product(E, row[:2])*pow(ref, -1, p) % p == ratios[2]
        if q == 97 and row[3] in (1, 2, 14, 96):
            print(row[3], row[:2], ratios)
        nxt = rows[(i+L) % (q-1)]
        ratios = [v*nxt[j]*pow(row[j], -1, p) % p for j, v in enumerate(ratios)]
    assert len(seen) == 6 and ratios == [1, 1, 1]
    print(q, p, len(rows), 'signed endpoints verified')


if __name__ == '__main__':
    check(SeededWalk(3).cover)
    for p, q in [(1213, 1231), (1483, 1447), (3931, 4021), (7603, 7477)]:
        check(EisensteinCover.from_primes(p, q))
