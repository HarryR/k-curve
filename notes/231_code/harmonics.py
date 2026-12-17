"""Check scalar ambiguity and the two-column harmonic labels in AUTOS.md."""


from draft import Curve, Eis, Hurwitz, SeededWalk, StarProfile, W


def distance(s, h):
    z, v = Eis(s, h), Eis(1, 1)
    q = Hurwitz.from_eis_coords(W*z, W*v)
    assert q.eis_coords() == (Eis(-h, s-h), Eis(-1, 0))
    readings = q.metrics()
    assert readings == Hurwitz.from_eis_coords(z, v).metrics()
    assert readings.area == s-h
    return readings


def phases(s, j, k):
    # Exponents of the two character values relative to fixed primitive roots.
    return j*s % 97, k*s % 79


def check_transposition():
    cover = SeededWalk(3).cover
    M, pair = cover.modulus, cover.pair
    assert M == 7663
    def row(t):
        return cover.points(Eis(t))

    def subtract(X, Y):
        return pair.add(X, pair.act(Eis(-1), Y))

    s,h = 215,210
    S,H = row(s),row(h)
    expected = (5,1654,6009,7658)
    assert {z for z in range(M) if z*z % M == 25} == set(expected)
    for mask, delta in enumerate(expected):
        # Bit 0 swaps B, bit 1 swaps A.
        X = (H[0] if mask & 2 else S[0], H[1] if mask & 1 else S[1])
        Y = (S[0] if mask & 2 else H[0], S[1] if mask & 1 else H[1])
        assert subtract(X,Y) == row(delta)
        i,j = ((s+h+sign*delta)*pow(2,-1,M) % M for sign in (1,-1))
        assert (row(i),row(j)) == (X,Y)
        assert (i*j-s*h) % M == 0
    assert pair.act(Eis(3834),row(2)) == row(5)
    small, large = subtract(S,H), subtract(S,row(5582))
    assert small == row(5) == ((32,67),(57,92))
    assert large == row(2296) == ((54,39),(57,92))
    curves = (Curve.toy(79,3),Curve.toy(97,5))
    def profiles(points):
        return tuple(StarProfile.point(E,P) for E,P in zip(curves,points))

    assert profiles(small) == profiles(large)
    assert profiles(small)[0] == ((15,29),43,27)
    # Reuse the collision in the reference register before subtracting.
    assert subtract(S,small) == row(210)
    assert subtract(S,large) == row(-2081)
    print('Four local sign choices verified. Ticks 5 and 2296 share both profiles.')


def check():
    check_transposition()
    M = 97*79
    s = 5 + 14*15
    assert s == 20 + 13*15 == 215
    assert distance(s,210) == (45171,45181)
    assert distance(s,195) == (42306,42346)
    assert distance(210,s).area == -5
    assert distance(s,s).area == 0
    for h in range(M):
        assert distance(s+M,h).area % M == (s-h) % M
    assert phases(s,1,1) == (21,57)
    # Hold b=15 fixed. As a varies, every x is compatible with this s.
    splits = {((s-15*a) % M,a) for a in range(M)}
    assert len({x for x,a in splits}) == M
    assert all((x+15*a) % M == s for x,a in splits)
    for j in range(97):
        for k in range(79):
            assert phases(5+14*15,j,k) == phases(20+13*15,j,k)
    # A nonunit b restricts x to one coset without making it unique.
    assert {(s-79*a) % M for a in range(M)} == set(range(s % 79,M,79))
    print('All 7663 possible x for b=15, 97 possible x for b=79.')


if __name__ == '__main__':
    check()
