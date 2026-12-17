"""Regression tests for the paper, the recomputed certificate and its controls."""
from fractions import Fraction as F
import json
from pathlib import Path
import unittest
from unittest.mock import patch

import review


class ReviewRecord(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = Path(__file__).resolve().parents[1]
        cls.data = json.loads(json.dumps(review.compute("both")))

    def test_replay_and_isolated_record(self):
        def record(file):
            return json.loads((self.root/"results"/file).read_text("utf8"))
        self.assertEqual(self.data, record("review.json"))
        self.assertEqual(self.data["II"], record("audit_two.json"))

    def test_published_enclosures(self):
        source = (self.root/"manuscript"/"mirror.tex").read_text("utf8")
        lo, hi = map(F, self.data["II"]["rate"])
        self.assertLess(hi-lo, F(3, 10**34))
        for bound in self.data["II"]["rate"]:
            self.assertIn(bound, source)
        self.assertIn(self.data["finite"]["phase_zero"], source)
        proof = (self.root/"manuscript"/"rotation.tex").read_text("utf8")
        for k in ("rate", "slope", "turn_preliminary"):
            for bound in self.data["I"][k]:
                self.assertIn(bound, proof)
        for word, bound in self.data["I"]["losses"].items():
            self.assertIn(word, proof)
            self.assertIn(bound[:10], proof)

    def test_ties_prefix_and_denominators(self):
        results = self.data["finite"]
        for port, wins, ties in [("1", [1, 2, 4], [2, 2, 2, 2]),
                                 ("3/2", [1], [2, 2, 1, 6])]:
            rows = results[port]
            self.assertEqual([r["count"] for r in rows], [2**n for n in range(1, 17)])
            self.assertEqual([len(r["ties"]) for r in rows[3::4]], ties)
            self.assertEqual([r["n"] for r in rows if r["optimum"] == r["prefix"]], wins)
            for r in rows:
                self.assertEqual(results["phase_zero"][:r["n"]] in r["ties"], r["n"] in wins)
                self.assertLessEqual(F(r["prefix"]), F(r["optimum"]))

    def test_ambiguous_prefix_is_rejected(self):
        with self.assertRaisesRegex(ArithmeticError, "prefix"):
            review.finite(["0.24", "0.25"])

    def test_incompatible_bounds_are_rejected(self):
        with patch("review.first", return_value={"rate": ["0", "0.1"]}), \
             patch("audit_two.audit", return_value=self.data["II"]):
            with self.assertRaisesRegex(ArithmeticError, "certificates"):
                review.compute("both")
