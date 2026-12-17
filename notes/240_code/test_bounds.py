"""Check the raw exponent representation and the interpolation capacity limit."""
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from itertools import combinations
from unittest import TestCase
from unittest.mock import patch

if __package__:
    from . import bounds as b, check
else:
    import bounds as b
    import check


class BoundTests(TestCase):
    def setUp(self) -> None:
        self.query = b.Query.for_model(next(check.models()))

    def test_fixed_payload_and_work(self) -> None:
        with patch.object(b, "exponents", wraps=b.exponents) as probes:
            description = b.describe(self.query)
        self.assertEqual(probes.call_count, 28)
        self.assertEqual((len(description.columns), len(b.Forms._fields), self.query.bits),
                         (28, 9, 29))
        payload = description.pack()
        self.assertEqual(len(payload), 914)
        encoded = int.from_bytes(payload, "big")
        for column in reversed(description.columns):
            for x in reversed(column):
                encoded, residue = divmod(encoded, 1 << self.query.bits)
                sign = 1 << (self.query.bits-1)
                self.assertEqual((residue ^ sign)-sign, x)
        self.assertEqual(encoded, 0)

    def test_reject_extra_columns_and_oversized_values(self) -> None:
        columns = b.describe(self.query).columns
        with self.assertRaises(ValueError):
            b.Description(self.query, columns+columns[:1])
        for n in (-self.query.limit-1, self.query.limit+1):
            with self.assertRaises(ValueError):
                b.Description(self.query, (columns[0]._replace(t=n), *columns[1:]))

    def test_reconstruct_signed_terms(self) -> None:
        columns = b.describe(self.query).columns
        for z in ((-2, 1, 3, -4, 0, 25), (1, -2, -1, 3, -2, -5),
                  (2, 2, -6, -3, 1, 7)):
            basis = [1, *z, *(x*(x-1)//2 for x in z),
                     *(x*y for x, y in combinations(z, 2))]
            actual = b.Forms(*(sum(a*x for a, x in zip(basis, row, strict=True))
                               for row in zip(*columns)))
            self.assertEqual(actual, b.exponents(self.query, *z))
            low, high, theta, ell, nu, k = z
            i = low+self.query.radix*high
            a, c = self.query.curve.order*i+2, -self.query.curve.order
            # Independent rank-two D and theta degrees from nets.tex.
            self.assertEqual(actual.gamma_lambda,
                             a*a+c*c-a*c-1+(self.query.curve.order*self.query.curve.order-1)*(i*i+i+1))
            self.assertEqual(2*actual.t, theta**2-theta+ell**2-ell+nu**2+nu+2*nu*k)
            self.assertEqual(actual.energy, low**2+high**2)

    def test_node_capacity(self) -> None:
        self.query.check_nodes(self.query.curve.p-1)
        self.assertEqual(self.query.cutoff, 6_997_120_512)
        for count in (0, self.query.curve.p, self.query.cutoff+1):
            with self.assertRaises(ValueError):
                self.query.check_nodes(count)

    def test_model_and_radix_are_independent(self) -> None:
        for curve in check.models():
            default = b.Query.for_model(curve)
            self.assertTrue(default.isolated)
            self.assertFalse(b.Query(curve, 4*(default.radix-1)+1).isolated)
            for radix in (3, default.radix, 7):
                q = b.Query(curve, radix)
                q.check_nodes(curve.p-1)
                with self.assertRaises(ValueError):
                    q.check_nodes(curve.p)
                packed = b.describe(q)
                self.assertEqual(len(packed.pack()), (9*28*q.bits+7)//8)
                self.assertEqual(q.max_energy, 2*(radix//2)**2)
                self.assertEqual(packed.columns[2].u1,
                                 b.exponents(q, radix, 0, 0, 0, 0, 0).u1
                                 -packed.columns[0].u1)
                self.assertEqual(packed.columns[0].theta2,
                                 -(curve.order*(curve.order+2)+curve.order**2-1))
                if radix != default.radix:
                    self.assertNotEqual(q.cutoff, default.cutoff)
                    self.assertNotEqual(packed.columns, b.describe(default).columns)

    def test_cli_selection(self) -> None:
        other = list(check.models())[-1]
        args = ["check.py", "--field", str(other.p), "--b", str(other.b), "--radix", "7"]
        output = StringIO()
        with patch("sys.argv", args), redirect_stdout(output):
            check.main()
        self.assertIn(f"p={other.p} b={other.b} M={other.order} radix=7", output.getvalue())
        self.assertIn(f"{b.Query(other, 7).cutoff+1:,}", output.getvalue())
        for invalid in (["--radix", "4"], ["--field", "0"], ["--b", "3"],
                        ["--controls"]):
            with patch("sys.argv", ["check.py", *invalid]), redirect_stderr(StringIO()), \
                 self.assertRaises(SystemExit) as error:
                check.main()
            self.assertEqual(error.exception.code, 2)

    def test_audit_stops_at_the_capacity_check(self) -> None:
        output = StringIO()
        with patch.object(b, "exponents", wraps=b.exponents) as probes, \
             patch.object(b.Query, "check_nodes", autospec=True,
                          side_effect=ValueError("capacity")) as capacity, \
             redirect_stdout(output):
            b.audit(self.query)
        self.assertEqual(probes.call_count, b.WIDTH)
        capacity.assert_called_once_with(self.query, self.query.cutoff+1)
        self.assertIn("Ungrouped plan rejected", output.getvalue())
        self.assertIn("No scalar computed", output.getvalue())
