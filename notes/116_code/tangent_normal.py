"""Run python3 -Werror -m notes.116_code.tangent_normal [--example]."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from importlib import import_module

import numpy as np
from sympy import Matrix, symbols

from draft import Chord, CompanionPair, Curve, TangentFrame, TangentWalk

planes = import_module("notes.96_code.potential")
encode = import_module("notes.101_code.tangent").encode
normals = import_module("notes.115_code.normals")
R, S = (50, 5), (1, 43)


def times(k, v, p):
    return tuple(k*x % p for x in v)


def check_projection():
    # Basis order (01,23,02,03,12,13) on (x0,x1,y0,y1). Evaluate the
    # four mixed minors at beta, reducing beta^2 to -1-beta.
    t = symbols("t")
    weights = Matrix([0, 0, 1, t, t, -1-t])
    out = Matrix(planes.PAIR.tolist()).inv()*weights
    assert 4*out == Matrix([0, 0, 0, -1, -t, 1+t])


def canonical_minors(frame):
    def limbs(vector):
        x, y = map(frame.curve.lift, vector)
        return np.array([x.a, x.b, y.a, y.b])

    return planes.wedge(limbs(frame.tangent), limbs(frame.radial))


def check_affine(E, expected):
    p = E.p
    points = E.all_points()
    slopes, lines, pairs, vectors = Counter(), set(), set(), set()
    projected = set()
    isotropic = []
    for P in points:
        x, y = P
        frame = TangentFrame(E, P)
        V, W = frame.tangent, frame.radial
        assert frame.components(V) == (1, 0) and frame.components(W) == (0, 1)
        assert (V[0]*W[1]-V[1]*W[0]) % p == 6*E.b % p
        # On these prime-order groups the affine x,y are both nonzero.
        recovered_y = V[0]*pow(2, -1, p) % p
        recovered_x = 3*(recovered_y**2-E.b)*pow(V[1], -1, p) % p
        assert (recovered_x, recovered_y) == P
        chord = Chord.through(E, P, P)
        m = chord.slope
        assert m == V[1]*pow(V[0], -1, p) % p
        c, d = encode(E, P)
        projected.add((c, m))
        assert m*d % p == (-3) % p and (2*chord.offset + c*y) % p == 0
        # Differentiate m=3x^2/(2y) along V; also check against doubling.
        dm = (12*x*y*y-9*x**4)*pow(2*y*y, -1, p) % p
        assert dm == 2*(x-E.add(P, P)[0]) % p
        assert (dm+2*m*m)*pow(6, -1, p) % p == x
        if (1+m*m) % p == 0:
            isotropic.append(P)
        slopes[m] += 1
        lines.add((m, chord.offset))
        vectors.add(V)
        pairs.add(frame.areas())
        # Check the pushforward of an independently scaled tangent, as
        # distinct from evaluating the canonical tangent at the image.
        assert TangentFrame(E, E.phi(P)).components((E.beta*V[0], V[1])) == (E.beta, 0)
        neg = TangentFrame(E, E.mul(-1, P))
        assert neg.components((V[0], -V[1])) == (p-1, 0)
        minors = canonical_minors(frame)
        assert np.array_equal(canonical_minors(neg), -planes.J*minors)
        assert np.array_equal(minors @ planes.PAIR, np.concatenate(frame.areas()))
        for a, h in [(0, 0), (1, 0), (0, 1), (7, 3), (p-1, 1)]:
            U = tuple((a*v+h*w) % p for v, w in zip(V, W))
            assert frame.components(U) == (a, h)
            A, D = frame.areas(U)
            assert sum(i*i for i in A) == sum(i*i for i in D)
            assert TangentFrame.coefficient_from_dual(E, D) == a
    assert len(projected) == len(lines) == len(vectors) == len(points)
    assert (len(slopes), len(pairs)) == expected
    print(f"order {E.order} over {p}, b={E.b}: {len(slopes)} slopes, "
          f"{len(lines)} lines, {len(pairs)} intrinsic area pairs, "
          f"{len(isotropic)} isotropic tangents")
    if p == 79:
        assert Counter(slopes.values()) == {1: 24, 2: 24, 4: 6}
        assert slopes[70] == 4
    if (p, E.b) == (97, 5):
        assert set(isotropic) == {(78, 18), (78, 79)}
    if (p, E.b) == (67, 2):
        assert TangentFrame(E, (66, 1)).areas() == TangentFrame(E, (66, 66)).areas()


def check_turns(pair):
    E = pair.curve
    for a in range(E.p):
        s, t, u = pair.companion_turns(a)
        assert u == (s-t) % 1
        assert (float(s), float(t)) == normals.phases(a, E.pi)
        assert pair.companion_turns(-a) == tuple(-x % 1 for x in (s, t, u))
        assert pair.companion_turns(E.beta*a) == (-t % 1, u, -s % 1)
    # The odd (sine) part has three independent columns on both grids.
    for period in [E.pi, E.annihilator()]:
        z = period.conj()
        freq = (z.a, z.b, z.a-z.b)
        assert len({sign*i % period.norm() for sign in (1, -1) for i in freq}) == 6


def check_walk(pair):
    E = pair.curve
    walk = TangentWalk(E, R)
    doubled = TangentFrame(E, E.add(R, R))
    assert walk.at(2).point == doubled.point == (78, 9)
    for vector, scale in [(walk.at(2).vector, 11), (times(2, doubled.tangent, E.p), 2)]:
        _, D = doubled.areas(vector)
        assert TangentFrame.coefficient_from_dual(E, D) == scale
    states, tags = [], defaultdict(set)
    for i in range(walk.period):
        v = walk.at(i)
        frame = TangentFrame(E, v.point)
        A, D = frame.areas(v.vector)
        a = TangentFrame.coefficient_from_dual(E, D)
        assert a == v.coefficient == walk.coefficient(v.point, v.vector)
        assert pair.companion_turns(a) == pair.companion_turns(pow(13, i, E.p))
        tags[v.point].add(a)
        states.append((A, D))
    assert len(tags) == 96 and all(len(group) == 13 for group in tags.values())
    assert len(set(states)) == 1245
    assert states[114] == states[738]
    assert [(walk.at(i).point, walk.at(i).coefficient) for i in (114, 738)] == [
        ((24, 70), 21), ((24, 9), 21)]
    assert E.mul(14, R) == walk.at(193).point == (25, 67)
    assert pair.transfer_label(14) == walk.at(193).coefficient == 36
    assert pair.encode(walk.at(193).point, 36)[1] == (82, 92)
    assert len(set(zip(states, states[1:]+states[:1]))) == 1248
    print("1,248 transported scales verified, 13 per point; 1,245 distinct area pairs, "
          "1,248 distinct consecutive pairs")


def example(pair):
    E = pair.curve
    print("Point       slope   intercept   derivative along V")
    for P in E.all_points():
        chord = Chord.through(E, P, P)
        if chord.slope == 70:
            dm = 2*(P[0]-E.add(P, P)[0]) % E.p
            print(f"{P!s:12} 70      {chord.offset:2}          {dm:2}")
    walk = TangentWalk(E, R)
    print("Step   Point      vector        doubled D          a    phase numerators over 79")
    for n in (1, 97, 193):
        v = walk.at(n)
        frame = TangentFrame(E, v.point)
        _, D = frame.areas(v.vector)
        a = TangentFrame.coefficient_from_dual(E, D)
        turns = tuple(int(x*E.p) for x in pair.companion_turns(a))
        print(f"{n:4}   {v.point!s:10} {v.vector!s:12}  {D!s:16} {a:3}   {turns}")
    assert frame.areas()[1] == (28, 8, 4)


def check(pair):
    check_projection()
    for p, b, counts in [(79, 3, (54, 96)), (97, 5, (54, 78)), (31, 3, (18, 42)),
                         (67, 7, (42, 76)), (67, 2, (54, 71)), (97, 10, (60, 102)),
                         (109, 11, (84, 126)), (139, 2, (102, 161))]:
        check_affine(Curve.toy(p, b), counts)
    check_turns(pair)
    check_walk(pair)
    for invalid in (None, (0, 0)):
        try:
            TangentFrame(pair.curve, invalid)
        except ValueError:
            continue
        raise AssertionError("invalid affine point accepted")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    pair = CompanionPair(Curve.toy(79, 3), Curve.toy(97, 5), S)
    if parser.parse_args().example:
        example(pair)
    else:
        check(pair)
