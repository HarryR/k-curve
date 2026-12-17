"""Check the integer envelope against actual mixed and integer group forms."""
from dataclasses import replace
from math import sqrt
from unittest import TestCase

if __package__:
    from .frontier import bound, candidates, leading_cost, minimum_degree, optima
    from .toy_frontier import Trial, measure, mixed_plan, models, periods
else:
    from frontier import bound, candidates, leading_cost, minimum_degree, optima
    from toy_frontier import Trial, measure, mixed_plan, models, periods

from groups import groups, node_count, shifted_pairs
from manuscript import Sphere, Transformed, prepare


class Frontier(TestCase):
    def verify(self, plan: Transformed, axes: int) -> None:
        sphere = plan.sphere
        row = bound(sphere.curve.p.bit_length(), axes, sphere.params.d)
        self.assertEqual(row.params, sphere.params)
        self.assertLessEqual(len(plan.basis), row.rank)
        for term in plan.terms:
            self.assertLessEqual(term.bounds.H_W, row.ordinary)
            self.assertLessEqual(term.bounds.H_C, row.quotient)
            self.assertLessEqual(term.bounds.cutoff, row.cutoff)
            for group in groups(plan, term):
                self.assertLessEqual(group.dimension, row.dimension)
                self.assertLessEqual(group.C, row.variable)
                self.assertLessEqual(group.exponent_bound, row.exponent)
                self.assertLessEqual(len(group.shell_bounds), 2*row.params.g)
                self.assertGreater(periods(group), group.top_bound)
                pairs = sum(1 for _ in shifted_pairs(group))
                self.assertLessEqual(pairs, row.pairs)
                self.assertLessEqual(node_count(group, pairs), row.nodes)

    def test_query_bounds(self) -> None:
        for c in models():
            self.verify(mixed_plan(Trial(c, 0, 2, 5)), 2)
        c = next(models())
        self.verify(prepare(Sphere(c, 0, 2, 5)), 1)
        self.verify(mixed_plan(Trial(c, 0, 2, 5, levels=2)), 2)
        trial = Trial(c, 0, 2, 5, levels=3)
        self.assertEqual(trial.restrict(-1).levels, 3)
        data = measure(trial)
        self.assertEqual(data.degree, 8)
        self.assertEqual(data.peak, 3625994614918096)
        self.assertGreater(data.weighted, measure(replace(trial, levels=1)).weighted)

    def test_plateaus_and_ties(self) -> None:
        for k in (1, 2):
            for b in (8, 11, 17, 32, 128, 256, 393, 1024):
                rows = [bound(b, k, d) for d in range(1, bound(b, k).params.a+1)]
                self.assertEqual({r.params.g for r in rows},
                                 {r.params.g for r in candidates(b, k)})
                cap, clock = optima(b, k)
                self.assertEqual((cap.degree, cap.clock_squared),
                                 min((r.degree, r.clock_squared) for r in rows))
                self.assertEqual((clock.clock_squared, clock.degree),
                                 min((r.clock_squared, r.degree) for r in rows))
                q = (1 << (b-1))+1
                self.assertLessEqual(q**(cap.degree-1), cap.nodes)
                self.assertLess(cap.nodes, q**cap.degree)
                self.assertEqual(minimum_degree(q, q**2), 3)
            z = 1/sqrt(3*k)
            self.assertAlmostEqual(leading_cost(z, k), 2*sqrt(3/k))
            self.assertLess(leading_cost(z, k), leading_cost(z/2, k))
            self.assertLess(leading_cost(z, k), leading_cost(2*z, k))

    def test_degree_one_boundaries(self) -> None:
        self.assertEqual([optima(b, 2)[0].degree for b in (392, 393)], [2, 1])
        self.assertEqual([bound(b, 2).degree for b in (408, 409, 417, 418, 424, 425)],
                         [2, 1, 1, 2, 2, 1])
