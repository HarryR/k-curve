"""Run python3 -Werror -m notes.127_code.no_index from the repository root."""
from unittest.mock import patch

from draft import CoverPointMap, Eis, EisensteinCover
from draft.eisenstein import UNITS, ZERO


def check_direction(c, outer):
    E, F = c.pair.curve, c.pair.companion
    A = c.rho
    if not outer:
        E, F, A = F, E, c.pi
    source = 0 if outer else 1
    target = 1-source
    n = E.order
    m = CoverPointMap(c, indexed=False)
    transfer, reverse = (m.to_inner, m.to_outer) if outer else (m.to_outer, m.to_inner)
    # Independent reference points for the test only.
    P = [E.mul(k, c.marks[source]) for k in range(n)]
    images = []
    for k, pt in enumerate(P):
        r = Eis(k) % A
        hit = transfer(pt)
        assert hit.address == r and hit.point == c.points(r)[target]
        assert reverse(hit.point, shift=hit.return_shift).point == pt
        joined = m.join(pt, hit.point) if outer else m.join(hit.point, pt)
        assert joined == r
        images.append(hit.point)
    assert m.orbit_counts == (0, 0)
    # The address path must work even with the affine search disabled.
    grid = m._outer if outer else m._inner
    with patch.object(grid, "_scan", side_effect=AssertionError("unexpected search")):
        for k in range(n):
            hit = transfer(Eis(k)+A*Eis(-3, 5))
            assert (hit.point, hit.address) == (images[k], Eis(k) % A)

    # What can be seen from the target points alone? Compare each difference
    # against the seven fixed target increments, without reading its label.
    corrections = {c.points(-A*u)[target]: u for u in (ZERO, *UNITS)}
    assert len(corrections) == 7
    words = [() for _ in range(n)]
    counts = []
    power = 1
    while 3*power**2 <= 4*n:
        for k in range(n):
            now = images[power*k % n]
            after = images[2*power*k % n]
            diff = F.add(after, F.mul(-2, now))
            q = corrections[diff]
            words[k] += (q,)
            assert q == (2*(Eis(power*k) % A)).round_div(A)
        counts.append(len(set(words)))
        power *= 2
    assert counts[-1] == n
    for k, word in enumerate(words):
        s = ZERO
        for q in word:
            s = 2*s+q
        assert (A*s).round_div(power) == Eis(k) % A
    if n == 97:
        assert counts == [7, 31, 91, 97]
    if n == 79:
        assert counts == [7, 31, 73, 79]
    print(f"{n} -> {F.order}: {n} unindexed round trips, distinct crossing histories {counts}")


def check():
    L = Eis(47, -54)
    c = EisensteinCover(L, marks=((50, 5), (1, 43)))
    m = CoverPointMap(c, indexed=False)
    P = (25, 67)
    hit = m.to_inner(P)
    assert m.to_inner(Eis(6, 3)) == hit
    assert m.to_inner(P, shift=Eis(-1, -1)).point == (27, 26)
    assert m.to_outer(hit.address, shift=hit.return_shift).point == P
    assert m.to_inner(c.pair.curve.point(*P)) == hit
    assert set(m.outer_preimages(hit.point)) == {P, (41, 6)}
    assert m.inner_preimages(P) == ()
    assert m.orbit_counts == (0, 0)
    for side in (m.to_inner, m.to_outer):
        try:
            side((0, 0))
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")
    for cover in [c, EisensteinCover(L), EisensteinCover(L.conj()),
                  EisensteinCover(Eis(5, -6)), EisensteinCover.from_pi(Eis(9, 29))]:
        for outer in (True, False):
            check_direction(cover, outer)


if __name__ == "__main__":
    check()
