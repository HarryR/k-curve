"""Run python3 -Werror -m notes.205_code.marks. Only the toy pair is used."""
from draft import SeededWalk
from draft.tangent_calibration import tangent_coordinates


def check(E, G):
    n, p = E.order, E.p
    points = [E.mul(i, G) for i in range(n)]
    indices = {P: i for i, P in enumerate(points)}
    V = {P: tangent_coordinates(E, P) for P in points[1:]}

    def determinant(P, Q):
        a, b = V[P]
        c, d = V[Q]
        return (a*d-b*c) % p

    failures = {P for P in V if determinant(P, E.mul(4, P)) == 0}
    assert all(determinant(P, E.mul(2, P)) for P in V)
    if n == 97:
        P = (47, 39)
        assert indices[P] == 44 and E.mul(4, P) == (51, 48)
        assert failures == {Q for Q in V if Q[1] in (39, 40)}
        assert all((a+31*b) % p == 0 for Q, (a, b) in V.items()
                   if Q in failures or Q[1] in (31, 48))
    else:
        assert not failures

    # Fixed functions on the physical points. The sixth power is a toy
    # positive control built with known labels, not a point-only evaluator.
    readings = [
        {P: i**6 % n for i, P in enumerate(points)},
        {P: pow(P[0], 3, p) % n if P else 0 for P in points},
        {P: (V[P][0]*pow(V[P][1], -1, p) % p) % n if P else 0 for P in points},
    ]
    passed = [0]*len(readings)
    for R in points[1:]:
        orbit = [R, E.phi(R), E.phi(E.phi(R))]
        steps = orbit + [E.mul(-1, P) for P in orbit]
        neighbours = [[E.add(P, S) for S in steps] for P in points]
        for i, f in enumerate(readings):
            values = {(sum(f[Q] for Q in row) - 6*f[P]) % n
                      for P, row in zip(points, neighbours)}
            if i == 0:
                assert values == {6*pow(indices[R], 6, n) % n}
            passed[i] += int(len(values) == 1 and 0 not in values)
    assert passed == [n-1, 0, 0]
    print(n, 'rank failures for P,-P,4P:', len(failures), 'passing marks:', passed)


if __name__ == '__main__':
    cover = SeededWalk(3).cover
    for curve, mark in zip((cover.pair.curve, cover.pair.companion), cover.marks):
        check(curve, mark)
