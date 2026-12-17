"""Independent affine checks of mixed column changes, including quotient zeros."""
from dataclasses import replace
from math import isqrt, prod
from unittest import TestCase

if __package__:
    from .sqrt6 import Query, mixed_plan, parameters, measure
    from .annihilator import FourNet, annihilator, gate, path
else:
    from sqrt6 import Query, mixed_plan, parameters, measure
    from annihilator import FourNet, annihilator, gate, path

from groups import groups, shifted_pairs
from manuscript import Parameters, dot
from nets import FixedNet, Vector
from toy import Toy, models, multiple


class ShortRadix(Query):
    """Exercise composed quotients on the same models, outside the cost comparison."""
    @property
    def params(self) -> Parameters:
        normal = super().params
        smaller = (isqrt(normal.B-1)//2)**2+1
        return replace(normal, B=smaller, Y=smaller**normal.g)


def monomial(indices: Vector, z: Vector) -> int:
    if len(indices) == 2 and indices[0] == indices[1]:
        x = z[indices[0]]
        return x*(x-1)//2
    return prod(z[i] for i in indices)


class MixedColumns(TestCase):
    def verify(self, curve: Toy, center: int, probes: tuple[Vector, ...],
               collision: bool = False, query: type[Query] = Query) -> None:
        energy = max(dot(x, x) for x in probes)
        sphere = query(curve, center, len(probes[0]), energy)
        plan = mixed_plan(sphere)
        p = curve.p
        cm = annihilator(curve)
        before = FourNet(curve, curve.target, cm)
        after = FixedNet(curve, True)
        after.points = tuple(col.point for col in plan.basis)
        self.assertEqual(len({point[0] for point in after.points}), len(plan.basis))
        if collision:
            self.assertTrue(any(col.shift for col in plan.basis))
        T = tuple(zip(*(col.vector for col in plan.basis), strict=True))
        B, Y = sphere.params.B, sphere.params.Y
        steps = path(cm, Y)
        for x in probes:
            i = center+sum(digit*B**j for j, digit in enumerate(x))
            axes = ((i, -1, 0, 0), (0, 0, i, -1))
            z = [(0, 0, 0, 0)]
            for s in steps:
                scale = s.sign*s.odd*Y**s.place
                z.append(tuple(a+scale*b for a, b in zip(z[-1], axes[s.axis], strict=True)))
            total = 0
            for j, (step, term) in enumerate(zip(steps, plan.terms, strict=True)):
                # Compare against the original rank-four index, with no digit expansion.
                middle = tuple(a+b+offset for a, b, offset in
                               zip(z[j], z[j+1], (2, 0, 0, 0), strict=True))
                expected = [middle]
                for h, end in enumerate(z):
                    if h not in (j, j+1):
                        expected.extend([(end[0]+1, *end[1:])]*2)
                axis = axes[step.axis]
                ordinary = [f for f in term.factors if f.multiplier is None]
                quotients = [f for f in term.factors if f.multiplier is not None]
                self.assertEqual(len(ordinary), 2*len(steps)-1)
                self.assertEqual(len(quotients), step.depth)
                self.assertLessEqual(len(quotients), sphere.params.d)
                for f, index in zip(ordinary, expected, strict=True):
                    self.assertEqual(tuple(dot(row, f.index(x)) for row in T), index)
                    self.assertLessEqual(sum(map(abs, f.index(x))), term.bounds.H_W)
                scale = 1
                for f in quotients:
                    self.assertEqual(tuple(dot(row, f.index(x)) for row in T),
                                     tuple(scale*t for t in axis))
                    self.assertLessEqual(sum(map(abs, f.index(x))), term.bounds.H_C)
                    scale *= f.multiplier
                self.assertEqual(scale, step.odd*Y**step.place)
                ref = step.sign*before.quotient(scale, axis)*prod(before(v) for v in expected)
                if step.axis:
                    ref *= pow(cm.beta**2, i*i+i, p)
                value = plan.external(term, x)
                for f in term.factors:
                    v = f.index(x)
                    value *= after(v) if f.multiplier is None else after.quotient(f.multiplier, v)
                self.assertEqual(value % p, ref % p, (curve, i, j))
                total += value
            self.assertEqual(total % p, gate(before, cm, steps, Y, i))
            self.assertEqual(bool(total % p), multiple(p, curve.base, i) == curve.target)

    def test_every_model(self) -> None:
        for c in models():
            with self.subTest(p=c.p, b=c.b):
                self.verify(c, 0, ((1, -2), (-2, 1), (0, 0)))
                # Force a duplicate column at i=B, then a hit with a nontrivial phase at i=4.
                B = Parameters.for_curve(c).B
                target = multiple(c.p, c.base, B)
                self.assertIsNotNone(target)
                self.verify(replace(c, target=target), -B, ((0, 2), (-1, 1)), collision=True)
                target = multiple(c.p, c.base, 4)
                self.assertIsNotNone(target)
                self.verify(replace(c, target=target), 3, ((1,), (-1,)))

    def test_composed_quotients(self) -> None:
        for c in models():
            with self.subTest(p=c.p, b=c.b):
                target = multiple(c.p, c.base, 4)
                self.assertIsNotNone(target)
                self.verify(replace(c, target=target), -1, ((0, 1), (1, -1)),
                            query=ShortRadix)

    def test_signed_forms(self) -> None:
        c = next(models())
        plan = mixed_plan(Query(c, -1, 2, 5))
        for term in plan.terms:
            bases = plan.fixed_bases(term)
            for group in groups(plan, term):
                pairs = tuple(shifted_pairs(group))
                z = (1, -2)+(0,)*(group.dimension-2)
                f = group.forms(z)
                powers = [0]*len(f.powers)
                for pair in pairs:
                    powers[pair.unit] += pair.coefficient*monomial(pair.monomial, z)
                external = prod(pow(b, a, c.p) for b, a in
                                zip(bases, powers[-len(bases):], strict=True))
                # Zero angles except L=1 in a reflected slice.
                signed = (-1)**(f.sign-group.parts.count(-1))*external
                self.assertEqual(signed % c.p, plan.external(term, z[:2]))
                self.assertEqual(len(f.tests), term.step.depth)

    def test_clocks_and_digit_restrictions(self) -> None:
        for n in (1 << j for j in range(3, 17)):
            param = parameters(n)
            self.assertGreater(param.B**param.a, 1 << n)
            self.assertGreaterEqual(param.Y**(2*param.d), param.B**param.a)
            self.assertLess(2*(param.g-1)*param.d, param.a)
            self.assertLess((param.d-1)**2*(n-1).bit_length(), 6*n)
            self.assertGreaterEqual(param.d**2*(n-1).bit_length(), 6*n)
        sphere = Query(next(models()), 0, 2, 5)
        child = sphere.restrict(-2)
        self.assertEqual(child.params, sphere.params)
        self.assertEqual(child.center, -2*sphere.params.B)
        self.verify(child.curve, child.center, ((1,),))
        self.verify(child.curve, child.center+1, ((),))
        summary = measure(mixed_plan(sphere))
        steps = path(annihilator(sphere.curve), sphere.params.Y)
        self.assertEqual(summary.groups, sum((sphere.params.g+2)**s.depth for s in steps))
        self.assertEqual(summary.expanded, sum((2*sphere.params.g+3)**s.depth for s in steps))
