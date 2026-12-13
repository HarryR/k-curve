"""Flat distances, oriented sixth moments and exact first passage on the tori.
Run python3 -Werror -m notes.121_code.potential from the repository root.
"""
from collections import Counter
from fractions import Fraction
from importlib import import_module
from math import gcd

from sympy import GF, Matrix, Poly, Symbol
from sympy.polys.matrices import DomainMatrix

from draft import Curve, Eis
from draft.eisenstein import UNITS

exact = import_module("notes.120_code.exact")


def directions(w, n):
    return [s*pow(w, i, n) % n for s in (1, -1) for i in range(3)]


def lap(values, k, steps):
    return sum(values[(k+u) % len(values)] for u in steps) - 6*values[k]


def mark_test(E, R):
    """Compare oriented sixth powers of field lifts, with and without reflection."""
    n = E.order
    cal = exact.Calibration(E, R)
    def features(P):
        x, y = P
        d = -2*y*pow(x*x, -1, E.p) % E.p
        z = [E.lift(t) for t in (x, y, d)]
        return [pow(E.scalar_ev(v), 6, n) for t in z for v in (t, t.conj())]

    rows = {}
    for P in E.all_points():
        c = exact.orbit(E, P)
        vec = [1, *features(P), cal.values[c]]
        assert rows.setdefault(c, vec) == vec
    # Include an arbitrary affine offset on nonidentity orbits. An arbitrary
    # value at O cannot repair inconsistency already present on these rows.
    A = DomainMatrix.from_Matrix(Matrix(list(rows.values()))).convert_to(GF(n))
    ranks = A[:, :-1].rank(), A.rank()
    assert ranks[1] == ranks[0] + 1
    print(f"order {n}: field lift rank {ranks[0]}, with H {ranks[1]}")


def geometry(period, w, expected):
    n = period.norm()
    def read(z):
        return (z.a + z.b*w) % n

    assert read(period) == 0 and (w*w+w+1) % n == 0
    steps = directions(w, n)
    assert steps == [read(u) for u in UNITS]
    sites = [Eis(k) % period for k in range(n)]
    radii = [z.norm() for z in sites]
    charge = [6-lap(radii, k, steps) for k in range(n)]
    assert min(charge) >= 0 and sum(charge) == 6*n
    assert sum(d != 0 for d in charge) == sum(d % n != 0 for d in charge) == expected
    sixth = [read(z**6) for z in sites]
    for k, z in enumerate(sites):
        assert read(z) == k and sixth[k] == pow(k, 6, n)
        assert lap(sixth, k, steps) % n == 6
        assert sum((z+u)**6 for u in UNITS) - 6*z**6 == Eis(6)
        assert sum((z+u).norm()-radii[(k+v) % n] for u, v in zip(UNITS, steps)) == charge[k]
        assert read((z+period)**6) == sixth[k]
    a, b = Eis(1, 3), Eis(2, 3)
    assert a.norm() == b.norm() == radii[read(a)] == radii[read(b)] == 7
    assert sixth[read(a)] != sixth[read(b)]
    print(f"grid {n}: {expected} wraps, {n-expected} interior sites, "
          f"squared radius 7 gives {sixth[read(a)]} and {sixth[read(b)]}")
    return charge, sixth


def first_passage(counts, n):
    # O has time zero. Its term drops out of each nonidentity row.
    A = Matrix([[6*int(c == d) - counts[c][d] for d in counts] for c in counts])
    assert gcd(int(A.det()), n) == 1
    times = A.inv()*Matrix([6]*len(counts))
    return {c: Fraction(int(v.p), int(v.q)) for c, v in zip(counts, times)}


def hitting(E, R):
    """Solve the exact first-step equations using the coordinate orbits only."""
    n = E.order
    rot = [R, E.phi(R), E.phi(E.phi(R))]
    steps = rot + [E.mul(-1, P) for P in rot]
    key = lambda P: exact.orbit(E, P)
    reps = {key(P): P for P in E.all_points()}
    counts = {c: Counter(key(E.add(P, Q)) for Q in steps) for c, P in reps.items()}
    T = first_passage(counts, n)
    T[None] = Fraction(0)
    assert T[key(R)] == n-1
    cal = exact.Calibration(E, R)
    for P in [None, *E.all_points()]:
        t = T[key(P)]
        assert 6*t - sum(T[key(E.add(P, Q))] for Q in steps) == (6 if P else 6*(1-n))
        assert -t.numerator * pow(t.denominator, -1, n) % n == cal.values[key(P)]
    return T


def small_cover():
    # Direct rational check on the 13 x 7 cover. Rotation 16 reduces to 3 and 2.
    n = 91
    steps = directions(16, n)
    def orbit(k):
        return min(k*u % n for u in steps)
    reps = sorted({orbit(k) for k in range(1, n)})
    counts = {k: Counter(orbit(k+u) for u in steps) for k in reps}
    T = first_passage(counts, n)
    T[0] = Fraction(0)
    for k in range(n):
        t = T[orbit(k)]
        assert 6*t - sum(T[orbit(k+u)] for u in steps) == (6 if k else 6*(1-n))
        assert -t.numerator * pow(t.denominator, -1, n) % n == pow(k, 6, n)
    print("cover 13 x 7: all 91 exact rational times checked")


def kernel_degree(char, other, rotation):
    """Compute the common factor with X^other - 1 in characteristic char."""
    x = Symbol("x")
    symbol = sum(x**u for u in directions(rotation, other)) - 6
    f = Poly(symbol, x, modulus=char)
    return f.gcd(Poly(x**other - 1, x, modulus=char)).degree()


def check_cover(E):
    n, p = E.order, E.p
    assert kernel_degree(n, p, E.beta) == kernel_degree(p, n, E.glv_lambda()) == 1
    print(f"cover {n} x {p}: only the constant root in both cross checks")


if __name__ == "__main__":
    E, F = Curve.j0(79, 3), Curve.j0(97, 5)
    rho, pi = E.annihilator(), E.pi
    for period, w, count, k, defect in [(rho, 35, 36, 14, 32), (pi, 55, 30, 36, 18),
                                         (rho*pi, 4400, 306, 984, 0)]:
        charge, H = geometry(period, w, count)
        assert charge[k] == defect
        print(f"  label {k}: distance Laplacian {6-defect}, H = {H[k]}")
    for curve, mark, P in [(E, (50, 5), (25, 67)), (F, (1, 43), (82, 92))]:
        mark_test(curve, mark)
        times = hitting(curve, mark)
        t = times[exact.orbit(curve, P)]
        print(f"  {P}: mean steps {t}, negative residue "
              f"{-t.numerator*pow(t.denominator, -1, curve.order) % curve.order}")
    small_cover()
    for p, b in [(7, 3), (79, 3), (97, 5), (31, 3), (67, 2), (97, 10), (109, 11), (139, 2), (661, 23)]:
        check_cover(Curve.j0(p, b))
    # The cross check is substantive, even for two split prime sizes.
    assert kernel_degree(37, 31, 5) == 7
