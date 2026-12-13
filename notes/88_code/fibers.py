"""Trace form and branch polynomial of a chord pencil. Run python3 -m notes.88_code.fibers."""
from collections import Counter
from sympy import Matrix, Poly, discriminant, expand, symbols

from draft import ChordChart, ChordFrame, Curve


def check():
    m, a, b = symbols('m a b')
    D = expand((m*m-3*a)**2 - 4*(3*a*a-2*b*m))
    assert expand(discriminant(D, m) + 110592*(a**3-b**2)**2) == 0

    # Multiplication by z on the basis 1,z of k[m,z]/(z^2-D).
    Z = Matrix([[0, D], [1, 0]])
    gram = Matrix(2, 2, lambda i, j: (Z**(i+j)).trace())
    assert gram == Matrix.diag(2, 2*D)

    E, Q = Curve.toy(79, 3), (25, 67)
    chart = ChordChart.at(E, Q)
    F = Poly(D.subs({a: Q[0], b: Q[1]}), m, modulus=E.p)
    assert F.is_sqf
    assert sorted((f.degree(), e) for f,e in F.factor_list()[1]) == [(1,1),(3,1)]
    print('branch polynomial:', F.factor_list())
    sizes = Counter()
    for P in [None, *E.all_points()]:
        f = ChordFrame(E, P, Q)
        t = f.state().slope
        sizes[t] += 1
        if t is not None:
            z = (P[0]-f.third[0]) % E.p
            assert (z*z-int(F.eval(t))) % E.p == 0
            assert (z == 0) == (P == f.third)
    for t in range(E.p):
        chi = pow(int(F.eval(t)), (E.p-1)//2, E.p)
        assert sizes[t] == {0:1, 1:2, E.p-1:0}[chi]
    assert sizes[None] == 2 and sizes[chart.to_slope(None)] == 1
    print('finite rational fiber sizes:', Counter(sizes[t] for t in range(E.p)))
    print('vertical fiber:', sizes[None], 'rational branch slope:', chart.to_slope(None))


if __name__ == '__main__':
    check()
