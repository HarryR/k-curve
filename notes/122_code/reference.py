"""Chosen marks on the toy common cover. Run python3 -Werror -m notes.122_code.reference."""
from math import gcd

from draft import CompanionPair, Curve, Eis
from draft.eisenstein import UNITS


def check():
    E, F = Curve.j0(79, 3), Curve.j0(97, 5)
    R, S = (50, 5), (1, 43)
    pair = CompanionPair(E, F, S)
    M = E.order*F.order
    L = E.pi*E.annihilator()
    A = ((25, 67), (27, 26))
    G = ((25, 67), (82, 92))

    def add(X, Y):
        return E.add(X[0], Y[0]), F.add(X[1], Y[1])

    def scale(k, X):
        return E.mul(k, X[0]), F.mul(k, X[1])

    def at(t):
        # The forward map uses only the two chosen configurations.
        return add(A, scale(t, G))

    def signed_tick(t):
        # First signed angle in the original marking, in units of 1/M.
        return 101*t % M

    assert at(0) == A and at(1) == ((31, 66), (36, 2))
    assert at(2) == ((34, 53), (14, 79))
    assert at(3492) == G
    assert scale(79, add(G, scale(-1, A))) == (None, None)
    print("chosen origin", A, "step", G, "one", at(1), "two", at(2))

    # Original labels are used only for comparing coordinate systems.
    a, g = 5543, 984
    assert scale(a, (R, S)) == A and scale(g, (R, S)) == G
    assert pow(g, -1, M) == 880
    assert Eis(g) % L == Eis(-5, -5) == 5*Eis(0, 1)**2
    seen = set()
    for t in range(M):
        X = at(t)
        h = (a+g*t) % M
        assert X == scale(h, (R, S))
        assert (h-a)*pow(g, -1, M) % M == t
        j = int(M*pair.difference_turns(pair.difference_address(h, h))[0])
        assert (j-signed_tick(a))*pow(signed_tick(g), -1, M) % M == t
        seen.add(X)
    assert len(seen) == M
    print("all", M, "sites checked, old frame to chosen frame and back")

    generators = [h for h in range(M) if gcd(h, M) == 1]
    shortest = {Eis(h) % L for h in generators if (Eis(h) % L).norm() == 1}
    assert len(generators) == 7488 and shortest == set(UNITS)
    print(len(generators), "generators,", len(shortest), "preserve the unit ring")

    # A permutation respecting signs, rotations, the origin and the unit
    # still gives a closed difference around every triangle.
    U = [s*pow(4400, i, M) % M for s in (1, -1) for i in range(3)]
    f = list(range(M))
    for u in U:
        i, j = 2*u % M, 3*u % M
        f[i], f[j] = f[j], f[i]
    assert len(set(f)) == M and (f[0], f[1]) == (0, 1)
    assert all(f[u*i % M] == u*f[i] % M for i in range(M) for u in U)

    def delta(i, j):
        return (f[j]-f[i]) % M

    assert (delta(0, 1)+delta(1, 2)+delta(2, 0)) % M == 0
    assert delta(0, 1) == 1 and delta(1, 2) == 2
    failures = sum(delta(i, (i+1) % M) != 1 for i in range(M))
    print("false calibration passes every closed triangle but fails", failures, "unit steps")


if __name__ == "__main__":
    check()
