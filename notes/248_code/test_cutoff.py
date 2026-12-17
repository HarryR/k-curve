"""Regression checks for the fixed-abscissa pencil and its count comparisons."""
import csv
from pathlib import Path
from unittest import TestCase

from cutoff import NOTES, Trial, mixed_plan, models, pencil, revised, rows
from probe import probe
from schedule_cost import empty_slope, rows as schedules


def saved(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


class CutoffTests(TestCase):
    def test_pencils(self) -> None:
        for c in models():
            plan = mixed_plan(Trial(c, 0, 2, 5, levels=3))
            g, d, ext = pencil(plan)
            self.assertEqual((12*d-g*g) % c.p, 0)
            self.assertNotEqual(108*d**3*(c.b+d**3) % c.p, 0)
            for col in plan.basis:
                x = col.point[0]
                self.assertNotEqual((x-d)**2*(x+2*d) % c.p, 0)
            self.assertIn(ext, (1, 2))
            params = plan.sphere.params
            for old, new in zip(plan.terms, revised(plan).terms, strict=True):
                if any(f.multiplier is not None for f in old.factors):
                    self.assertFalse(empty_slope(old.bounds.cutoff, params.B, params.g))
                    self.assertTrue(empty_slope(new.bounds.cutoff, params.B, params.g))
                for f in new.factors:
                    self.assertGreaterEqual(new.bounds.cutoff, (f.multiplier or 1)**2)

    def test_endpoint(self) -> None:
        for c in models():
            results = probe(c)
            self.assertEqual(len(results), 12)
            for _, bound, actual in results:
                self.assertLessEqual(actual, bound)

    def test_modes(self) -> None:
        cohort = list(rows(0, 2, 5, 3))
        values = [{k: str(v) for k, v in a._asdict().items()} for a in cohort]
        self.assertEqual(values, saved(Path(__file__).with_name("cutoff.csv")))
        old = saved(NOTES/"246_code"/"modes.csv")
        for a, b in zip(cohort, old, strict=True):
            self.assertEqual(a.old_K, int(b["K"]))
            self.assertEqual(a.old_modes, int(b["quotient_slots"] or 0))
        self.assertEqual(sum(a.modes for a in cohort), 28265)

    def test_schedules(self) -> None:
        data = list(schedules(0, 2, 5, 3))
        saved_data = saved(Path(__file__).with_name("calls.csv"))
        self.assertEqual([{k: str(v) for k, v in a._asdict().items()} for a in data], saved_data)
        for a, b in zip(data, saved(NOTES/"245_code"/"spectrum.csv"), strict=True):
            self.assertEqual((a.p, a.curve_b, a.link, a.part, a.cap),
                             (int(b["p"]), int(b["b"]), int(b["term"]), b["part"], int(b["cap"])))
            self.assertLess(944*a.nodes, int(b["total_nodes"]))
            self.assertLess(512*a.upper, int(b["lower"]))
            self.assertGreater(a.p**a.degree, a.nodes)
