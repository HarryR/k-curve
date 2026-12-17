"""Independent checks for the finite degree experiment."""
import csv
from dataclasses import replace
from functools import cache
from pathlib import Path
from unittest import TestCase
from unittest.mock import patch

if __package__:
    from . import deformation, degrees as d, toy
else:
    import deformation
    import degrees as d
    import toy


class DegreeTests(TestCase):
    def test_data_and_orders(self) -> None:
        models = list(d.models())
        self.assertEqual(len(models), 10)
        for c in models:
            # A second nonidentity witness and the Hasse bound certify the order.
            self.assertIsNone(toy.multiple(c.p, c.target, c.order))
            self.assertGreater((2*c.order-c.p-1)**2, 4*c.p)
        rows = list(d.results())
        self.assertEqual(len(rows), 120)
        self.assertTrue(all(0 < r.leading_coefficient < r.p and
                            r.p < r.growth < r.K_actual < r.K_sufficient for r in rows))
        with Path(__file__).with_name("degrees.csv").open(newline="") as fp:
            table = csv.reader(fp)
            self.assertEqual(next(table), list(d.Result._fields))
            self.assertEqual([tuple(map(int, row)) for row in table], rows)

    def test_point_and_order_costs(self) -> None:
        for c in d.models():
            with patch.object(toy, "smaller_root", side_effect=AssertionError), \
                 patch.object(toy, "multiple", wraps=toy.multiple) as multiply, \
                 patch.object(toy, "add", wraps=toy.add) as add:
                self.assertTrue(toy.on_curve(c.p, c.b, c.target))
                with self.assertRaisesRegex(ValueError, "invalid affine input"):
                    replace(c, target=(c.target[0], 2*c.target[1] % c.p))
                multiply.assert_not_called()
                replace(c)
                multiply.assert_called_once_with(c.p, c.base, c.order)
                self.assertLessEqual(add.call_count, 2*c.order.bit_length())

    def test_fixture_setup_budget(self) -> None:
        # Guard against a residue table or a field-sized loop in setup.
        def short_range(*args: int) -> range:
            values = range(*args)
            self.assertLessEqual(len(values), 4*8)
            return values

        with patch.object(toy, "range", short_range, create=True), \
             patch.object(d, "range", short_range, create=True), \
             patch.object(toy, "smaller_root", wraps=toy.smaller_root) as root:
            self.assertEqual(sum(1 for _ in d.results()), 120)
            # Thirteen twists were examined to obtain the ten certified models.
            self.assertEqual(root.call_count, 2*13)

    def test_degree_uses_the_family_query(self) -> None:
        c = next(d.models())
        first = next(d.families(c))
        narrow = next(d.families(c, radix=3))
        a, b = d.degree(first, 1), d.degree(narrow, 1)
        assert a and b
        self.assertNotEqual(a.growth, b.growth)
        self.assertNotEqual(a.clearing, b.clearing)
        self.assertEqual(b.K_sufficient, narrow.query.cutoff)
        self.assertEqual(b.clearing, b.deg_D*narrow.query.clearing_power)
        with self.assertRaises(ValueError):
            d.degree(narrow, narrow.query.max_energy+1)

    def test_same_curve_different_deformation(self) -> None:
        c = next(d.models())
        first, second = d.families(c)
        a, b = d.degree(first, 5), d.degree(second, 5)
        assert a and b
        self.assertEqual(a.K_actual, 113_824_805)
        self.assertEqual(a.growth, b.growth)
        self.assertEqual(b.K_actual-a.K_actual, first.query.clearing_power)
        self.assertIsNone(d.degree(first, 7))
        # A split deformation with an actual cancellation in the top theta term.
        case = d.cancellation_case()
        special = d.degree(case, 5)
        assert special
        self.assertEqual(d.leading(case, c.order*11+2, -c.order), 0)
        self.assertEqual(special.drop, 1)
        self.assertEqual(special.K_actual, b.K_actual-1)
        self.assertNotEqual(special.leading_coefficient, 0)

    def test_endpoint_precision(self) -> None:
        c = next(d.models())
        s, _, _ = deformation.family(c.p, c.b)
        k = deformation.BOUND
        weights = deformation.at_one_weights(s, k)

        def read(series: deformation.Series) -> int:
            return sum(a*w for a, w in zip(series.a, weights)) % c.p

        # The functional is exact on every polynomial of degree <= k.
        power = s**0
        for _ in range(k+1):
            self.assertEqual(read(power), 1)
            power *= s
        # S^(k+1) vanishes modulo t^(k+1), although its value at one is 1.
        self.assertEqual(read(power), 0)
        self.assertEqual(read(s**k)*read(s), 1)
        with self.assertRaises(ValueError):
            deformation.at_one_weights(s, deformation.DEGREE)
        with self.assertRaises(ValueError):
            deformation.at_one_weights(s*s, k)

    def test_full_small_polynomials(self) -> None:
        for c in d.models():
            with self.subTest(p=c.p, b=c.b):
                self.check_polynomials(next(d.families(c)))

    def check_polynomials(self, family: d.Family) -> None:
        c = family.curve
        expansion = deformation.expand(family)
        with patch.object(deformation, "to_s", side_effect=AssertionError):
            values = deformation.at_one(expansion)
        den, polys = deformation.coefficients(expansion)
        x, y = c.base
        u, v = c.target
        dx = u-x
        p, b = c.p, c.b
        self.assertEqual(den, (4*y*y)**6*dx**2 % p)
        # Constant-size division polynomials and tangent determinants.
        expected = {
            (1, 0): 1, (2, 0): 2*y, (3, 0): 3*x**4+12*b*x,
            (4, 0): 4*y*(x**6+20*b*x**3-8*b*b),
            (-2, -1): (3*x*x*dx-2*y*(v-y))*pow(dx, -2, p),
            (-1, -1): -1, (0, -1): -1, (1, -1): dx,
            (2, -1): 2*y*(v+y)+3*x*x*dx,
        }
        self.assertEqual(polys.keys(), expected.keys())
        for key, value in expected.items():
            self.assertEqual(values[key], value % p, key)
            self.assertEqual(sum(polys[key]) % p, den*value % p, key)
            self.assertFalse(any(polys[key][deformation.BOUND+1:]))
        # D_* = E1^6 (x2-x1)^2. Each E1 has degree four.
        a1, a2 = family.slopes
        cross = a2-a1 if a2 != a1 else family.xi[1]-family.xi[0]
        clear = pow(a1, 12, c.p)*cross**2
        clear_degree = 24+2*int(a2 != a1)
        for n, m in ((1, 0), (2, 0), (3, 0), (4, 0), (0, -1), (2, -1)):
            poly = polys[n, m]
            bound = clear_degree+d.cap(n, m)
            self.assertFalse(any(poly[bound+1:]))
            self.assertEqual(poly[bound], clear*d.leading(family, n, m) % c.p)

    def test_dominant_index(self) -> None:
        # Check the analytic maxima and the competing upper bounds without
        # walking the Cartesian digit grid.
        default = d.Query.for_model(next(d.models()))
        for j, index in enumerate((0, 5, 6, None, 10, 11, None, None, 12)):
            self.assertEqual(d.highest(default, j), index)
            if index is None:
                continue
            for c in d.models():
                m = c.order
                for f in d.families(c):
                    row = d.degree(f, j)
                    assert row
                    delta = row.deg_D-8

                    def flipped(x: int, y: int) -> int:
                        return d.cap(x, -y)-delta*x*y

                    terminal = m*index+2
                    mixed = (flipped(m*index, -m)+flipped(terminal, -m)
                             -flipped(index, -1))
                    self.assertLess(mixed, row.growth)
                    if index:
                        # For every other i, |Mi+2| <= MI-2 since M >= 4.
                        other = d.cap(m*index, -m)-d.cap(index, -1)+d.cap(terminal-4, -m)
                        self.assertLess(other, row.growth)

    def test_ward_leading_terms(self) -> None:
        for c in d.models():
            for family in d.families(c):
                self.check_ward(family)

        self.check_ward(d.cancellation_case())

    def check_ward(self, family: d.Family) -> None:
        """Propagate two adjacent Laurent coefficients from small Tate seeds."""
        c = family.curve
        p = c.p
        a, b = family.slopes
        q = 1-c.b
        da = (family.xi[0]+2*a-2*a*a)*pow(a, -1, p) % p
        db = (family.xi[1]+2*b-2*b*b)*pow(b, -1, p) % p
        dq = (6*q-1)*pow(q, -1, p) % p
        Pair = tuple[int, int]

        def seed(i: int, j: int) -> Pair:
            # Direct terms of the theta series without a period shift.
            weight = i*i+j*j-i*j-1
            first = second = 0
            self.assertLessEqual(abs(i)+abs(j), 4)
            for l in range(-3, 5):
                k = l*(l-1)//2
                u, v = i*(i-1)//2+i*l, j*(j-1)//2+j*l
                gap = d.cap(i, j)-weight+u+v+4*k
                self.assertGreaterEqual(gap, 0)
                value = (-1 if (l+weight) % 2 else 1)*pow(q, k, p)*pow(a, u, p)*pow(b, v, p)
                if gap == 0:
                    first += value
                    second += value*(k*dq+u*da+v*db-weight+i*(i-j)*a+j*(j-i)*b)
                elif gap == 1:
                    second += value
            return first % p, second % p

        def multiply(x: Pair, y: Pair) -> Pair:
            return x[0]*y[0] % p, (x[0]*y[1]+x[1]*y[0]) % p

        @cache
        def ward(i: int, j: int) -> Pair:
            if not j and i < 0:
                return multiply((-1, 0), ward(-i, 0))
            if (not j and i <= 4) or (j == -1 and -3 <= i <= 2) or j == 1:
                return seed(i, j)
            h, k = i % 2, j % 2
            if not (h or k):
                h = 2
            x, y = (i+h)//2, (j+k)//2
            u, v = i-x, j-y
            goal = d.cap(i, j)+d.cap(h, k)

            def term(n: int, m: int, r: int, s: int) -> Pair:
                degree = d.cap(n+1, m)+d.cap(n-1, m)+2*d.cap(r, s)
                self.assertIn(goal-degree, (0, 1))
                value = multiply(multiply(ward(n+1, m), ward(n-1, m)),
                                 multiply(ward(r, s), ward(r, s)))
                return value if degree == goal else (0, value[0])

            plus, minus = term(x, y, u, v), term(u, v, x, y)
            lead, next_term = ward(h, k)
            inverse = pow(lead, -1, p)
            first = (plus[0]-minus[0])*inverse % p
            second = (plus[1]-minus[1]-first*next_term)*inverse % p
            self.assertEqual(first, d.leading(family, i, j))
            return first, second

        for j in range(family.query.max_energy+1):
            i = d.highest(family.query, j)
            if i is not None:
                for n, m in ((i, -1), (c.order*i, -c.order), (c.order*i+2, -c.order)):
                    drop, coefficient = d.top(family, n, m)
                    self.assertEqual(ward(n, m)[drop], coefficient)
