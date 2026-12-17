"""Regression tests for the paper, the recomputed certificate and its controls."""
from fractions import Fraction as F
import json
from pathlib import Path
import unittest
from unittest.mock import patch

import review
import paper_checks
import shutil
import tempfile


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
        # Check roles and order, not the presence of unbound numeric strings.
        paper_checks.check_paper(self.data)
        self.assertLess(F(self.data["II"]["rate"][1])-F(self.data["II"]["rate"][0]),
                        F(3,10**34))

    def test_bad_source_is_rejected_even_without_digest(self):
        docs = paper_checks.sources()
        for stem,old,new in [
            ("mirror",r"t &\le 0.389",r"t &\ge 0.389"),
            ("mirror",r"t &\ge 0.389",r"t &\le 0.389"),
            ("mirror","(3+t)/14","(3+t)/15"),
            ("mirror",r"\omega}<f",r"\omega}\le f"),
            ("mirror",r"(-1)^i s_i=1",r"(-1)^i s_i=-1"),
            ("rotation","01111222","00111222"),
            ("rotation","0.314360167806087246","0.314360167806087247"),
            ("rotation",r"\le\tau\le",r"\ge\tau\le"),
            ("blocks","-11051","-11052"),
            ("blocks",r"(1+\eta)u_H",r"(1-\eta)u_H"),
            ("blocks","28 rounds","20 rounds"),
            ("blocks","0.46503224282","0.46503224281"),
            ("checks","95.92","95.91"),
            ("checks","95.92 & 6","95.92 & 5")]:
            with self.subTest(old=old):
                edited=docs.copy()
                self.assertIn(old,edited[stem])
                edited[stem]=edited[stem].replace(old,new,1)
                with self.assertRaisesRegex(ArithmeticError,"Manuscript mismatch"):
                    paper_checks.check_sources(self.data,edited)

    def test_reversed_bound_and_commented_decoy(self):
        docs=paper_checks.sources()
        lo,hi=self.data["II"]["rate"]
        docs["mirror"]=docs["mirror"].replace(r"t &\le "+hi,r"t &\le "+lo+" % "+hi)
        with self.assertRaisesRegex(ArithmeticError,"ordered rate"):
            paper_checks.check_sources(self.data,docs)

    def test_pdf_digest_damage(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name in (*paper_checks.FILES,paper_checks.MANIFEST):
                dest=Path(tmp)/name
                dest.parent.mkdir(exist_ok=True,parents=True)
                shutil.copyfile(self.root/name,dest)
            paper_checks.check_paper(self.data,Path(tmp))
            (Path(tmp)/"output/pdf/aperiodic-mirror.pdf").write_bytes(b"%PDF-stale")
            with self.assertRaisesRegex(ArithmeticError,"digest"):
                paper_checks.check_paper(self.data,Path(tmp))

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
