"""Check the S3 rank-defect pattern and its relation to folded navigation."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from sympy import GF, primerange
from sympy.polys.matrices import DomainMatrix

from draft import Curve, Eis, ExtensionCurve, Frame, division_polynomial
from draft.base import Point
from draft.eisenstein import UNITS_NEG_W as UNITS
from draft.extension import Fqe, FqPoint


def fold_mod_four(word):
    """First column of the CF fold, reduced at every step."""
    a, b, c, d = 1, 0, 0, 1
    for digit in word:
        assert digit.b == 0
        q = digit.a % 4
        a, b, c, d = (a * q + b) % 4, a, (c * q + d) % 4, c
    return Eis(a, c)


def twist_indicator(residue):
    """Rank defects are rational in exactly the phases taking pi to ±1 mod 4."""
    return tuple((u * residue).a % 4 in (1, 3) and (u * residue).b % 4 == 0
                 for u in UNITS)


def defect_abscissae(p, b):
    return {x for x in range(p) if (x**6 + 20 * b * x**3 - 8 * b**2) % p == 0}


def quotient_coordinate(point: FqPoint, e: Fqe, coefficient: Fqe) -> Fqe | None:
    """Coordinate on the quotient by negation and translation by (e, 0)."""
    if point is None or point[0] == e:
        return None  # Infinity on the quotient.
    shifted_x = point[0] - e
    return shifted_x + coefficient * shifted_x.inv()


def check_folded_navigation(curve: Curve, frobenius_sign: int) -> None:
    """Check the rank-two S3 map against oriented translation by order-four points."""
    extension = ExtensionCurve(curve, 2)
    field = extension.F
    assert curve.pi.a % 4 == frobenius_sign % 4 and curve.pi.b % 4 == 0
    torsion = extension.torsion(4)
    assert len(torsion) == 12
    checks = 0
    for T in torsion:
        opposite_T = T[0], -T[1]
        assert extension.frobenius(T) == (T if frobenius_sign == 1 else opposite_T)
        H = extension.add(T, T)
        assert H is not None and H[1].is_zero()
        e = H[0]
        t = T[0] - e
        coefficient = field.embed(3) * e * e
        center = field.embed(2) * t
        numerator = field.embed(12) * e * (field.embed(2) * e + t)
        assert t * t == coefficient and not numerator.is_zero()
        assert not any(e.c[1:]) and not any(t.c[1:])
        for base_point in (None, *curve.all_points()):
            P = extension.embed(base_point)
            plus = extension.add(P, T)
            minus = extension.add(P, opposite_T)
            before = quotient_coordinate(P, e, coefficient)
            if before is None:
                expected = center
            elif before == center:
                expected = None
            else:
                expected = center + numerator * (before - center).inv()
            assert quotient_coordinate(plus, e, coefficient) == expected
            assert quotient_coordinate(minus, e, coefficient) == expected
            assert expected is None or not any(expected.c[1:])
            assert extension.frobenius(plus) == (plus if frobenius_sign == 1 else minus)
            if frobenius_sign == -1 and extension.add(P, P) is not None:
                assert plus is not None and minus is not None and plus[0] != minus[0]
            twice = extension.add(plus, T)
            assert twice == extension.add(P, H) and twice != P
            assert quotient_coordinate(twice, e, coefficient) == before
            checks += 1
    print(f"F_{curve.p}, b={curve.b}, Frobenius sign {frobenius_sign:+}: "
          f"{checks} order-four translation checks")


def check_cubic_folding() -> None:
    """Relate the S3 fiber at x=0 to the existing norm-three endomorphism."""
    curve = Curve.toy(19, 5)
    p, b = curve.p, curve.b
    points = [None, *curve.all_points()]
    kernel_step, loop_step = (0, 10), (1, 5)
    assert curve.mul(3, loop_step) == kernel_step
    assert curve.mul(9, loop_step) is None
    assert curve.tau(loop_step) is not None

    fibers: dict[Point, set[Point]] = {}
    for point in points:
        image = curve.tau(point)
        plus = curve.add(point, kernel_step)
        minus = curve.add(point, (0, -kernel_step[1] % p))
        assert curve.on_curve(image)
        assert image == curve.add(point, curve.mul(-1, curve.phi(point)))
        assert image == curve.tau(plus) == curve.tau(minus)
        assert curve.tau(curve.add(point, loop_step)) == curve.add(image, curve.tau(loop_step))
        fibers.setdefault(image, set()).add(point)
        if image is None:
            continue
        assert point is not None and plus is not None and minus is not None
        x1, x2, x3 = point[0], plus[0], minus[0]
        quotient_x = (1 - curve.beta)**2 * image[0] % p
        # The three roots, with multiplicity, of X^3 - quotient_x X^2 + 4b.
        assert (x1 + x2 + x3) % p == quotient_x
        assert (x1 * x2 + x1 * x3 + x2 * x3) % p == 0
        assert -x1 * x2 * x3 % p == 4 * b % p
        assert (x1 * x2)**2 % p == 4 * b * (x1 + x2) % p
        assert (x1 * x3)**2 % p == 4 * b * (x1 + x3) % p
    assert len(fibers) == 9 and all(len(fiber) == 3 for fiber in fibers.values())

    image_sizes = [len(points), len(fibers)]
    images = set(fibers)
    for _ in range(2):
        images = {curve.tau(point) for point in images}
        image_sizes.append(len(images))
    assert image_sizes == [27, 9, 3, 1]

    first, second = (1, 5), (8, 2)
    left, right = Frame.from_xy(curve, first), Frame.from_xy(curve, second)
    image_words = [Frame.from_xy(curve, curve.tau(point)).address() for point in (first, second)]
    assert left.address() == right.address() and left.s != right.s
    assert image_words[0] != image_words[1]
    print(f"Cubic image tower over F_{p}: {image_sizes}")
    print(f"Shared word {left.address()}, scales {left.s} and {right.s}, image words {image_words}")

    prime_curve = Curve.toy(79, 3)
    prime_points = [None, *prime_curve.all_points()]
    assert prime_curve.order == 97 and len({prime_curve.tau(point) for point in prime_points}) == 97
    print("On the order-97 toy group the same norm-three map permutes all 97 points")


def check_relation_fold() -> None:
    """Compare constant-width polynomial folding with transition rank."""
    curve = Curve.toy(79, 3)
    p, b = curve.p, curve.b
    representatives: dict[int | None, Point] = {None: None}
    features: dict[int, tuple[int, int, int]] = {}
    for point in curve.all_points():
        frame = Frame.from_xy(curve, point)
        assert frame.s is not None
        scale = curve.ev(frame.s)
        u, v, square, product, previous_square = scale, 0, scale * scale % p, 0, 0
        for digit in frame.address():
            q = curve.ev(digit)
            u, v = (q * u + v) % p, u
            square, product, previous_square = (
                (q * q * square + 2 * q * product + previous_square) % p,
                (q * square + product) % p, square,
            )
        assert u == point[0] and square == u * u % p
        assert product == u * v % p and previous_square == v * v % p
        features[u] = (1, u, square)
        representatives[u] = point

    target = (23, 2)
    z = target[0]
    coefficient = ((-4 * b * z, -4 * b, z * z),
                   (-4 * b, -2 * z * z, -2 * z),
                   (z * z, -2 * z, 1))
    polynomial = []
    incidence = []
    for P in representatives.values():
        neighbors = {None if Q is None else Q[0] for Q in (
            curve.add(P, target), curve.add(P, (z, -target[1] % p)),
        )}
        incidence.append([int(x in neighbors) for x in representatives])
        if P is None:
            continue
        row = []
        for y, right in features.items():
            x = P[0]
            value = sum(left_i * coefficient[i][j] * right_j
                        for i, left_i in enumerate(features[x])
                        for j, right_j in enumerate(right)) % p
            expected = ((x * y + y * z + z * x)**2 - 4 * (x + y + z) * (x * y * z + b)) % p
            assert value == expected
            assert (value == 0) == (y in neighbors)
            row.append(value)
        polynomial.append(row)

    polynomial_rank = DomainMatrix.from_list(polynomial, GF(p)).rank()
    affine_incidence_rank = DomainMatrix.from_list([row[1:] for row in incidence[1:]], GF(p)).rank()
    incidence_rank = DomainMatrix.from_list(incidence, GF(p)).rank()
    affine_nodes = len(features)
    assert polynomial_rank == 3 and affine_incidence_rank == affine_nodes
    assert incidence_rank == len(representatives)
    print(f"CF/S3 fold over F_{p}, {affine_nodes} x {affine_nodes} affine matrices: "
          f"polynomial rank {polynomial_rank}, zero-set rank {affine_incidence_rank}")
    print(f"Including infinity, full transition matrix rank {incidence_rank}/{len(representatives)}")


def main():
    curves = abscissae = rational_points = defects = 0
    for p in primerange(7, 100):
        if p % 3 != 1:
            continue
        for b in range(1, p):
            curve = Curve.toy(p, b)
            pi = curve.pi
            word = Frame.from_vector(None, Eis(pi.a), Eis(pi.b)).address()
            residue = fold_mod_four(word)
            assert residue == Eis(pi.a % 4, pi.b % 4) or residue == Eis(-pi.a % 4, -pi.b % 4)
            indicator = twist_indicator(residue)
            assert indicator == twist_indicator(pi)
            phases = [j for j, active in enumerate(indicator) if active]
            assert len(phases) == (2 if p % 4 == 1 else 0)
            for m in range(6):
                mode = sum((UNITS[(-m * j) % 6] for j in phases), Eis(0))
                expected = 2 * UNITS[(-m * phases[0]) % 6] if phases and m % 2 == 0 else Eis(0)
                assert mode == expected

            roots = defect_abscissae(p, b)
            assert curve.rational_torsion_x_count(4) == len(roots) == 6 * indicator[0]
            if b == 1:
                twists = {twist.u: twist for twist in curve.twists()}
                for u, active in zip(UNITS, indicator):
                    roots_on_twist = defect_abscissae(p, twists[u].weierstrass().b)
                    assert twists[u].rational_torsion_x_count(4) == len(roots_on_twist) == 6 * active
            psi4_over_y = division_polynomial(curve, 4)
            assert roots == {x for x in range(p)
                             if sum(c * x**i for i, c in enumerate(psi4_over_y)) % p == 0}
            for point in curve.all_points():
                exact_order_four = curve.mul(4, point) is None and curve.mul(2, point) is not None
                assert (point[0] in roots) == exact_order_four
                rational_points += 1
            curves += 1
            abscissae += p
            defects += bool(roots)

    print(f"{curves} curves, {abscissae} field abscissae, {rational_points} rational points")
    print(f"{defects} curves with six rank-defect abscissae")
    print("CF residues, rank defects, exact order four, and sextic Fourier selection all agree")
    check_folded_navigation(Curve.toy(13, 5), 1)
    check_folded_navigation(Curve.toy(13, 1), -1)
    check_cubic_folding()
    check_relation_fold()


if __name__ == "__main__":
    main()
