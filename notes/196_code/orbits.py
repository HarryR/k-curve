"""Run python3 -Werror -m notes.196_code.orbits from the repository root."""
from itertools import product

from draft import EisensteinCover, SeededWalk, TangentCalibration, tangent_coordinates


def wedge(a, b, p):
    return (a[0]*b[1]-a[1]*b[0]) % p


def experiment(E, G):
    p = E.p
    rho = -E.beta**2 % p
    assert pow(rho, 2, p) == E.beta and pow(rho, 3, p) == p-1
    points = [E.mul(i, G) for i in range(1, E.order)]
    truth = TangentCalibration(p-2, 1, 1)
    V = {P: tangent_coordinates(E, P) for P in points}
    r = {P: truth.read(E, P) for P in points}
    c = truth.read(E, None)

    def double(P):
        return E.add(P, P)

    def rotate(P):
        return E.mul(-1, E.phi(E.phi(P)))

    def orbit(P):
        row = []
        for _ in range(6):
            row.append(P)
            P = rotate(P)
        assert P == row[0] and len(set(row)) == 6
        return row

    def scale(k, v):
        return tuple(k*u % p for u in v)

    def apply(A, v):
        return tuple((x*v[0]+y*v[1]) % p for x,y in A)

    fits = silent = 0
    matrices = set()
    for P in points:
        Q = double(P)
        X, Y = orbit(P), orbit(Q)
        assert list(map(double, X)) == Y
        assert V[X[1]] == scale(rho, V[P])
        assert (r[X[1]]-c) % p == rho*(r[P]-c) % p
        assert (r[P]+r[X[3]]) % p == 2*c % p
        assert sum(r[T] for T in X[::2]) % p == 3*c % p
        assert (r[X[2]]-E.beta*r[P]) % p == (1-E.beta)*c % p
        silent += r[P] == c
        a, b, f = V[P], V[Q], V[double(Q)]
        det = wedge(a, b, p)
        for k in range(6):
            assert wedge(V[X[k]], V[Y[k]], p) == det*pow(rho,2*k,p) % p
            assert (r[Y[k]]-c)*(r[P]-c) % p == (r[X[k]]-c)*(r[Q]-c) % p
        if not det:
            continue
        fits += 1
        assert TangentCalibration.fit(E, [(T, r[T]) for T in (P,X[3],Q)]) == truth
        inv = pow(det, -1, p)
        # A = [b f] [a b]^{-1} on column vectors.
        A = tuple(((u*b[1]-v*a[1])*inv % p, (v*a[0]-u*b[0])*inv % p)
                  for u,v in zip(b,f))
        assert all(apply(A,V[T]) == V[double(T)] for T in X+Y)
        matrices.add(A)
    print('field',p,'fits',fits,'/',len(points),'silent starts',silent,
          'distinct two-orbit matrices',len(matrices))
    if p != 7:
        return
    X, Y = orbit(G), orbit(double(G))
    assert set(X+Y) == set(points) and double(double(G)) == rotate(G)
    A, = matrices
    assert all(apply(A,apply(A,v)) == scale(rho,v) for v in V.values())
    assert all(k*k % p != rho for k in range(p))
    print('A', A, 'readings', [[r[T] for T in row] for row in (X,Y)])
    frames = list(product(range(1,p),range(p),range(p)))
    def matches(frame, P, value):
        s,d,z = frame
        t,h = V[P]
        return (z+s*(t+d*h))%p == value

    sizes = [len(frames)]
    remaining = frames
    for T in [X[0],X[3],X[1],X[2],X[4],X[5]]+Y:
        remaining = [frame for frame in remaining if matches(frame,T,r[T])]
        sizes.append(len(remaining))
    print('marked survivors',sizes)
    assert sizes == [294,42]+[6]*5+[1]*6
    # First row anchored. Second row's cyclic alignment may be unknown.
    phases = {}
    for k in range(6):
        phases[k] = [frame for frame in frames if all(
            matches(frame,X[i],r[X[i]]) and matches(frame,Y[i],r[Y[(i+k)%6]])
            for i in range(6))]
    print('second-row phase fits',phases)
    assert sum(map(len, phases.values())) == 5
    assert all(double(X[i]) != Y[(i+k)%6] for k in range(1,6) for i in range(6))


if __name__ == '__main__':
    for cover in (EisensteinCover.from_primes(13,7), SeededWalk(3).cover):
        for E,G in zip((cover.pair.curve,cover.pair.companion),cover.marks):
            experiment(E,G)
