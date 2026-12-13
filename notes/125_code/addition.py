"""Run python3 -Werror -m notes.125_code.addition [--example]."""
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations_with_replacement, product

from draft import CoverState, Eis, EisensteinCover
from draft.eisenstein import ONE, UNITS, ZERO


def example(c):
    x, y = c.split(Eis(14) % c.rho), c.split(Eis(75) % c.rho)
    assert x == CoverState(36, Eis(1, 1)) and y == CoverState(36)
    assert set(c.branches(36)) == {x.branch, y.branch}
    for (a, b), expected in zip(combinations_with_replacement((x, y), 2),
                                 [(28, 49, 23), (89, 72, 0), (53, 16, 56)]):
        total, q = c.add(a, b)
        k, inner = c.labels(c.address(total))
        assert (k, total.center, total.offset) == expected and inner == 72
        print(f"outer {k:2}, ordinary inner {inner}, carry {q}, "
              f"center {total.center}, offset {total.offset}")
    # Repeated ordinary addition by the mark makes a full outer circuit.
    state, step = c.split(ZERO), c.split(ONE)
    for _ in range(97):
        state, _ = c.add(state, step)
    assert state == CoverState(0, ZERO, 18)
    assert c.points(c.address(state)) == (None, c.pair.companion.mul(18, c.marks[1]))
    print("After 97 unit steps", state)


def check(c):
    n, p = c.rho.norm(), c.pi.norm()
    E = c.pair.curve
    states = [c.split(Eis(k) % c.rho) for k in range(n)]
    assert sum(len(c.branches(a)) for a in range(p)) == n
    assert set(states) == {CoverState(a, b) for a in range(p) for b in c.branches(a)}
    for k, s in enumerate(states):
        assert c.labels(c.address(s)) == (k, s.center)
        for a in range(p):
            full = CoverState(s.center, s.branch, (a-s.center) % p)
            z = c.join(k, a)
            assert c.split(z) == full
            assert c.address(full) == z
    print(f"{n*p} common states round-tripped, branch counts",
          dict(Counter(len(c.branches(a)) for a in range(p))))

    # Walk through every offset with a fixed step. The origin is reached
    # again only after n*p steps, even though the centered lift returns at n.
    state = c.split(ZERO)
    step = c.split(ONE)
    for t in range(1, n*p+1):
        state, _ = c.add(state, step)
        assert state.centered() == states[t % n]
        assert (state.center+state.offset) % p == t % p
        assert (state == states[0]) == (t == n*p)

    lifts = [c.address(s) for s in states]
    pairs = [c.points(z) for z in lifts]
    crosses = [[ZERO]*n for _ in range(n)]
    for i, j in product(range(n), repeat=2):
        x, y = states[i], states[j]
        total, q = c.add(x, y)
        crosses[i][j] = q
        assert total.centered() == states[(i+j) % n]
        assert total.center == (x.center+y.center+E.ev(q)) % p
        assert total.offset == -E.ev(q) % p
        assert c.address(total) == (lifts[i]+lifts[j]) % c.period
        assert c.points(c.address(total)) == c.pair.add(pairs[i], pairs[j])
    counts = Counter(q for row in crosses for q in row)
    assert set(counts) <= {ZERO, *UNITS}
    print(f"{n*n} sums verified, {counts[ZERO]} zero carries, "
          f"unit counts {[counts[u] for u in UNITS]}")
    if n == 97:
        assert counts[ZERO] == 5485 and all(counts[u] == 654 for u in UNITS)

    # The outer result is modular addition. Equality of the exact carry sums
    # proves associativity simultaneously for all possible input offsets.
    for i, j, k in product(range(n), repeat=3):
        assert (crosses[i][j]+crosses[(i+j) % n][k]
                == crosses[j][k]+crosses[i][(j+k) % n])
    print(f"{n**3} ordered triples satisfy the carry identity")
    for s in (CoverState(-1), CoverState(0, ONE), CoverState(0, ZERO, p)):
        try:
            c.address(s)
        except ValueError:
            continue
        raise AssertionError("accepted invalid state")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    args = parser.parse_args()
    main = EisensteinCover(Eis(47, -54), marks=((50, 5), (1, 43)))
    example(main)
    if not args.example:
        check(main)
        check(EisensteinCover(Eis(5, -6)))
