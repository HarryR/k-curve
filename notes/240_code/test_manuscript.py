"""Checks of the manuscript's symbolic sphere construction on the toy models."""
from contextlib import redirect_stdout
from io import StringIO
from math import comb, prod
from unittest import TestCase
from unittest.mock import patch

if __package__:
    from . import check
    from .groups import groups, node_count, shifted_pairs
    from .manuscript import Parameters, Sphere, dot, prepare
    from .nets import FixedNet, Vector
    from .toy import Toy, add, models, multiple
else:
    import check
    from groups import groups, node_count, shifted_pairs
    from manuscript import Parameters, Sphere, dot, prepare
    from nets import FixedNet, Vector
    from toy import Toy, add, models, multiple


def monomial(indices: Vector, z: Vector) -> int:
    if len(indices) == 2 and indices[0] == indices[1]:
        v = z[indices[0]]
        return v*(v-1)//2
    return prod(z[i] for i in indices)


class ManuscriptTests(TestCase):
    def test_fixed_net_and_regular_zeros(self) -> None:
        for c in models():
            net = FixedNet(c, True)
            B = Parameters.for_curve(c).B
            self.assertEqual(net((2, 0)), 2*c.base[1] % c.p)
            self.assertEqual(net((1, -1)), (c.target[0]-c.base[0]) % c.p)
            for v in ((B, -1), (B**2, B), (-c.order, 1), (c.order, 0), (0, 0)):
                point = add(c.p, multiple(c.p, c.base, v[0]), multiple(c.p, c.target, v[1]))
                w = net(v)
                self.assertEqual(w == 0, point is None)
                if point is not None:
                    pair = net((v[0]+1, v[1]))*net((v[0]-1, v[1]))
                    self.assertEqual((c.base[0]-pair*pow(w, -2, c.p)) % c.p, point[0])
                else:
                    self.assertNotEqual(net.quotient(B, v), 0)
                self.assertEqual(net.quotient(B*B, v),
                                 net.quotient(B, (B*v[0], B*v[1]))*net.quotient(B, v) % c.p)

    def test_chain_against_transformed_values(self) -> None:
        # A single free digit in rank one gives rank two after the column change.
        # Both sides can thus use the fixed-index recurrence, including at v=0.
        for c in models():
            old = FixedNet(c, False)
            for digit in (0, -1):
                plan = prepare(Sphere(c, 0, 1, digit**2, search=False))
                first, second = plan.basis
                new = FixedNet(Toy(c.p, c.b, c.order, first.point, second.point), True)
                endpoints = [0, *(t.link.end for t in plan.terms)]
                self.assertEqual(endpoints[-1], c.order)
                total = 0
                for j, term in enumerate(plan.terms):
                    x = (digit,)
                    value = plan.external(term, x)
                    for f in term.factors:
                        v = f.index(x)
                        value *= new(v) if f.multiplier is None else new.quotient(f.multiplier, v)
                    a, b = endpoints[j:j+2]
                    expected = old.quotient(b-a, x)*old(((a+b)*digit+2,))
                    expected *= prod(old((h*digit+1,))**2 for i, h in enumerate(endpoints)
                                     if i not in (j, j+1))
                    self.assertEqual(value % c.p, expected % c.p)
                    total += value
                telescoped = old.quotient(c.order, (digit,))*old((c.order*digit+2,))
                telescoped *= prod(old((h*digit+1,))**2 for h in endpoints[1:-1])
                self.assertEqual(total % c.p, telescoped % c.p)
                self.assertEqual(total % c.p != 0, digit == 0)

    def test_shifted_columns_preserve_affine_indices(self) -> None:
        c = next(models())
        params = Parameters.for_curve(c)
        # Force a duplicate by taking Q equal to an existing radix column.
        target = multiple(c.p, c.base, params.B)
        assert target is not None
        sphere = Sphere(Toy(c.p, c.b, c.order, c.base, target), -params.Y, 2, 5)
        plan = prepare(sphere)
        self.assertTrue(any(col.shift for col in plan.basis))
        self.assertEqual(len({c.point[0] for c in plan.basis}), len(plan.basis))
        rows = tuple(zip(*(c.vector for c in plan.basis), strict=True))
        for col in plan.basis:
            self.assertEqual(col.point, add(c.p, multiple(c.p, c.base, col.vector[0]),
                                           multiple(c.p, target, col.vector[1])))
        ends = [0, *(t.link.end for t in plan.terms)]
        for j, term in enumerate(plan.terms):
            a, b = ends[j:j+2]
            self.assertEqual(b-a, term.link.odd*params.Y**term.link.place)
            self.assertTrue((b-a) % 2)
            ordinary = [f for f in term.factors if f.multiplier is None]
            quotients = [f for f in term.factors if f.multiplier is not None]
            self.assertLessEqual(len(ordinary), 4*params.d-1)
            self.assertLessEqual(len(quotients), params.d)
            self.assertEqual(term.bounds.clearing, len(ordinary)*term.bounds.H_W**2+
                             (term.bounds.H_C+2)**2*sum((f.multiplier or 0)**2 for f in quotients))
            for x in ((0, 0), (1, 0), (0, 1)):
                i = sphere.center+x[0]+params.B*x[1]
                expected = [((a+b)*i+2, -a-b)]
                for h, end in enumerate(ends):
                    if h not in (j, j+1):
                        expected.extend([(end*i+1, -end)]*2)
                for f, pair in zip(ordinary, expected, strict=True):
                    self.assertEqual(tuple(dot(r, f.index(x)) for r in rows), pair)
                scale = 1
                for f in quotients:
                    self.assertEqual(tuple(dot(r, f.index(x)) for r in rows), (scale*i, -scale))
                    assert f.multiplier is not None
                    scale *= f.multiplier
                self.assertEqual(scale, b-a)
        child = sphere.restrict(-1)
        self.assertEqual((child.center, child.width, child.energy), (sphere.center-params.B, 1, 4))

    def test_signed_groups_and_integral_basis(self) -> None:
        plan = prepare(Sphere(next(models()), 0, 2, 5))
        params = plan.sphere.params
        for term in plan.terms:
            count = 0
            for group in groups(plan, term):
                count += 1
                pairs = tuple(shifted_pairs(group))
                self.assertGreater(node_count(group, len(pairs)), plan.sphere.curve.p-1)
                # The finite difference probes must not visit digit spheres.
                with patch.object(type(group), "forms", autospec=True,
                                  side_effect=type(group).forms) as probe:
                    self.assertEqual(sum(1 for _ in shifted_pairs(group)), len(pairs))
                    self.assertEqual(probe.call_count, comb(group.dimension+2, 2))
                z = tuple((i % 5)-2 for i in range(group.dimension))
                forms = group.forms(z)
                powers = [0]*len(forms.powers)
                for pair in pairs:
                    powers[pair.unit] += pair.coefficient*monomial(pair.monomial, z)
                offset = len(powers)-len(plan.constants)
                self.assertEqual(tuple(powers[:offset]), forms.powers[:offset])
                for i, base in enumerate(plan.constants):
                    if base != 1:
                        self.assertEqual(powers[offset+i], forms.powers[offset+i])
                self.assertEqual(forms.powers[offset:], term.change_exponents(z[:2]))
                self.assertEqual(tuple(len(t) for t in forms.tests),
                                 tuple(1 if j == -1 else 2 for j in group.parts if j is not None))
            self.assertEqual(count, (params.g+2)**sum(f.multiplier is not None for f in term.factors))

    def test_reflection_inside_transformed_product(self) -> None:
        plan = prepare(Sphere(next(models()), 0, 2, 5))
        term = next(t for t in plan.terms if sum(f.multiplier is not None for f in t.factors) == 1)
        group = next(g for g in groups(plan, term) if -1 in g.parts)
        # The quotient is last. Fix w=b, and reflect L=1 to L=-1.
        b = term.factors[-1].multiplier
        assert b is not None
        coord, angle = group.coordinates[-2:]
        w_begin = group.dimension-(2*angle.levels+1)
        L_begin = w_begin-(2*coord.levels+1)
        z = [0]*group.dimension
        z[:2] = [1, -2]
        z[w_begin] = b
        left = group.forms(tuple(z))
        z[L_begin] = -1
        right = group.forms(tuple(z))
        self.assertEqual(left.tests, ((0,),))
        self.assertEqual(right.tests, ((b,),))
        self.assertEqual(left.sign-right.sign, 1)
        self.assertEqual(left._replace(tests=right.tests, sign=right.sign), right)
        self.assertEqual(left.energy, plan.sphere.energy)
        self.assertTrue(all(r <= limit for r, limit in
                            zip(left.shells, group.shell_bounds, strict=True)))

    def test_slope_indicators_in_transformed_product(self) -> None:
        plan = prepare(Sphere(next(models()), 0, 2, 5))
        term = next(t for t in plan.terms if sum(f.multiplier is not None for f in t.factors) == 1)
        for nu, k in ((1, 0), (-1, -1), (1, -1), (-1, 0)):
            total = 0
            for group in groups(plan, term):
                if group.parts[-1] == -1:
                    # Nonzero nu has no first-difference contribution through K.
                    continue
                z = [0]*group.dimension
                start = group.dimension-(2*group.coordinates[-1].levels+1)
                z[start] = k
                z[start-(2*group.coordinates[-2].levels+1)] = nu
                forms = group.forms(tuple(z))
                self.assertEqual(2*forms.exponent, nu*(nu+1+2*k))
                left, right = forms.tests[0]
                total += int(left >= 0)-int(right >= 0)
            self.assertEqual(total, int(nu >= 0)-int(k < 0))

    def test_cli_uses_manuscript_radix(self) -> None:
        out = StringIO()
        with patch("sys.argv", ["check.py", "--sphere", "0", "2", "5"]), redirect_stdout(out):
            check.main()
        self.assertIn(f"B={Parameters.for_curve(next(models())).B} ", out.getvalue())
        self.assertIn("without enumeration", out.getvalue())
        self.assertIn("No nodes evaluated", out.getvalue())
