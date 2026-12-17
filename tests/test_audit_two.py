"""Regression checks outside the isolated ratio-two proof."""
import csv
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import audit_two as proof
import aperiodic
from enclose import UNIT
import optics
from periods import physical

ROOT = Path(__file__).resolve().parents[1]


def read(name):
    return json.loads((ROOT/"results"/name).read_text(encoding="utf8"))


class SeparateProof(unittest.TestCase):
    def test_isolated_without_repository(self):
        with tempfile.TemporaryDirectory() as where:
            src = shutil.copyfile(ROOT/"audit_two.py", Path(where)/"audit_two.py")
            output = subprocess.check_output([sys.executable, "-I", "-S", str(src)], cwd=where)
        self.assertEqual(json.loads(output), read("audit_two.json"))

    def test_physical_matrix_identity(self):
        # Cross-check physical traces in unnormalized 1 and 2 optical coordinates.
        words = ["".join(w) for n in range(1, 9) for w in product("+-", repeat=n)]
        words += [proof.A, proof.B, proof.A+proof.B, proof.A+proof.B*2,
                  proof.A+proof.B*2+proof.A+proof.B*3]
        for w in words:
            signs = w*(1+len(w) % 2)
            cells = physical(signs)
            d = abs(signs.count("+")-signs.count("-"))
            x, _, _, y = proof.prod(signs)
            targets = [2**d+F(1, 2**d)+2, F((x+y)**2, 4**len(signs))]
            for long in (False, True):
                mat = optics.IDENTITY
                for letter in cells:
                    mat = optics.product(optics.layer(2 if letter == "H" else 1, long), mat)
                a, b, c, e = mat
                self.assertEqual(F((a+e)**2, a*e-b*c), targets[long])

    def test_log_rounding_and_scalar_corruption(self):
        for x, y in [(F(1), 0), (F(1, 2), -1), (F(1 << 500), 500)]:
            self.assertEqual(proof.log2(x)[0], y)
        for x in (F(3, 2), F(31, 77), F(101, 100000)):
            l, u = proof.log2(x)
            L, U = proof.log2(1/x)
            self.assertTrue(l+L <= 0 <= u+U)
        with self.assertRaises(ArithmeticError):
            proof.log2(F(0))
        # Just below two the first 160 fractional bits are unambiguously ones.
        self.assertEqual(proof.log2(F(2)-F(1, 2**600))[1], 1)
        # Just below sqrt(2), the first square straddles the decision boundary.
        with self.assertRaisesRegex(ArithmeticError, "ambiguous"):
            proof.log2(F(proof.isqrt(2 << 1200), 1 << 600))
        with self.assertRaises(ArithmeticError):
            proof.prod("++?")
        with self.assertRaises(ArithmeticError):
            proof.invariant([(-1, 0), (0, -1), (1, 0), (0, 1)], proof.U0, proof.V0)
        with patch.object(proof, "EPS", F(1, 10**60)):
            with self.assertRaisesRegex(ArithmeticError, "anchor"):
                proof.sandwiched()

    def test_coarser_support_proposal(self):
        # Rounding the proposed weights down affects the rate bound, while
        # the proof of the same coarse rectangle for u,v still succeeds.
        quantum = 10**33
        with patch.object(proof, "U0", proof.U0//quantum*quantum), \
             patch.object(proof, "V0", proof.V0//quantum*quantum):
            lo, hi, _, _, n = proof.rates()
        self.assertEqual(n, 256)
        self.assertTrue(F(2, 10**15) < hi-lo < F(2102, 10**18))
        self.assertTrue(lo <= F(read("audit_two.json")["rate"][1]) < hi)

    def test_graph_coverage_and_damage(self):
        data = read("audit_two.json")
        a, b = data["blocks"]
        templates = {w[i:i+27] for w in (a+a, a+b, b+a, b+b)
                     for i in range(len(w)-26)}
        self.assertEqual(set(data["windows"]), templates)
        self.assertEqual(len(data["excluded"]), 13)
        self.assertEqual({len(w) for w in templates}, {27})
        self.assertEqual(proof.graph(list(templates)), data["fork"])
        with self.assertRaises(ArithmeticError):
            proof.graph(list(templates)+["+"*27])
        with self.assertRaises(ArithmeticError):
            proof.graph(sorted(templates)[1:])
        with patch.object(proof, "A", "+"*29):
            with self.assertRaises(ArithmeticError):
                proof.blocks()

    def test_trace_valuation_on_all_short_block_products(self):
        for n in range(1, 7):
            for blocks in product((proof.A, proof.B), repeat=n):
                tr, _, _, d = proof.prod("".join(blocks))
                v = abs(tr+d)
                self.assertEqual(v & -v, 1 << (16*n+2*blocks.count(proof.B)))

    def test_old_enclosures_and_code(self):
        audit = read("audit_two.json")
        case = next(c for c in read("transition.json")["cases"] if (c["p"], c["q"]) == (2, 1))
        old = aperiodic.certificate(2, 1)
        for name, bounds in [("rate", [F(i, UNIT) for i in case["optimum"]]),
                             ("slope", [F(i, UNIT) for i in old["slope_ticks"]]),
                             ("turn", list(map(F, old["aligned_turn"])))]:
            lo, hi = map(F, audit[name])
            self.assertTrue(bounds[0] < lo <= hi < bounds[1])
        for w in map(F, audit["turn"]):
            f = 7*w-1
            for start in (0, 13771, 10**9, old["prefix"]-256):
                signs, cells = aperiodic.slice_at(old, start, 256)
                self.assertEqual(signs, "".join("+" if (i*w) % 1 < f else "-"
                                                for i in range(start, start+256)))
                self.assertEqual(cells, physical("+"*(start % 2)+signs)[start % 2:])

    def test_original_misalignment_and_controls(self):
        cert = aperiodic.certificate(2, 1)
        primal, dual = proof.sandwiched()
        self.assertEqual(len(cert["context"]), 528)
        excluded = read("audit_two.json")["excluded"]
        for choices, bound in [("++", "0.977521"), ("--", "0.999818"),
                               ("+-", None), ("-+", None)]:
            source = cert["context"].replace("?", choices[0], 1).replace("?", choices[1])
            core = source[260:268]
            self.assertEqual(core, choices[0]+"++--++"+choices[1])
            self.assertEqual([w for w in excluded if w in source], [core] if bound else [])
            # Independent rational support ratio on all primal edges and polar vertices.
            a, b, c, d = proof.prod(core)
            g = (F(proof.UH, proof.S)**core.count("+") *
                 F(proof.VH, proof.S)**core.count("-") * (1+proof.EPS)**2 * proof.S**2)
            top = max(F(i*(a*x+b*y)+j*(c*x+d*y), r*z)
                      for x, y, z in dual for i, j, r in primal)
            if bound:
                self.assertLess(g*top, F(bound))
            else:
                self.assertGreaterEqual(g*top, 1)

    def test_exact_anchor_and_tightest_exclusion(self):
        info=read("audit_two.json")
        w=info["exclusion_witness"]
        self.assertEqual(info["vertices"],[650,66,80])
        self.assertEqual((w["anchor"],w["depth"]),(proof.A+proof.B,28))
        self.assertEqual(F(w["primal_scale"]),F(1,10**308))
        self.assertLess(F(w["eta"]),F(13,10**7))
        bounds={s:F(x) for s,x in w["ratios"].items()}
        self.assertEqual(set(bounds),set(info["excluded"])|set(proof.MIXED))
        worst=max(info["excluded"],key=bounds.get)
        self.assertEqual(worst,"-++--++-")
        self.assertTrue(F("0.9998186") < bounds[worst] < F("0.999819"))
        self.assertTrue(all(bounds[s]>=1 for s in proof.MIXED))
        upper=info["upper_witness"]
        self.assertEqual(len(upper["polygon"]),650)
        for value in upper["relative_slack"]:
            self.assertTrue(F(2,10**45)<F(value)<F(3,10**45))

    def test_insufficient_depth_and_invalid_scales(self):
        with patch.object(proof,"DEPTH",20):
            ratios=proof.exclusion_bounds(proof.ANCHOR,proof.DEPTH)
            self.assertEqual(sum(ratios[s]<1 for s in proof.PATTERNS),9)
            with self.assertRaises(ArithmeticError):
                proof.certify_exclusions({})
        with patch.object(proof,"UL",proof.UL+1):
            with self.assertRaisesRegex(ArithmeticError,"scalar grid"):
                proof.exclusion_bounds(proof.ANCHOR,proof.DEPTH)
        with patch.object(proof,"UL",46503224281*10**37):
            with self.assertRaisesRegex(ArithmeticError,"scalar bounds"):
                proof.rates()

    def test_rounded_control_and_failed_tolerances(self):
        c,e=proof.A+2*proof.B,proof.A+3*proof.B
        for w in (c,c+e):
            _,_,charge=proof.rounded_anchor(w)
            self.assertGreater(charge,F(1,10**25))
            self.assertEqual(charge<F(1,10**19),w==c+e)
        primal,dual=proof.sandwiched()
        self.assertEqual((len(primal),len(dual)),(80,120))
        live,removed,counts=proof.windows(primal,dual)
        data=read("audit_two.json")
        self.assertEqual((live,removed,counts),(data["windows"],data["excluded"],data["surviving_counts"]))

    def test_wrong_sign_rule_and_missing_pattern(self):
        with patch.object(proof,"PATTERNS",proof.PATTERNS[:-1]):
            with self.assertRaises(ArithmeticError):
                proof.certify_exclusions({})
        with patch.object(proof,"PATTERNS",proof.PATTERNS[:-1]+(proof.MIXED[0],)):
            with self.assertRaisesRegex(ArithmeticError,"unproved exclusion"):
                proof.certify_exclusions({})

    def test_search_denominators(self):
        with (ROOT/"results"/"priority_screen.csv").open(encoding="utf8", newline="") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), 379)
        self.assertEqual(len({r["identifier"].lower() for r in rows}), 374)
        self.assertEqual(len({r["title"].lower() for r in rows}), 368)
        for database in ("openalex", "crossref"):
            for i in range(1, 9):
                group = [int(r["rank"]) for r in rows if
                         r["index"] == database and int(r["query"]) == i]
                n = 4 if i == 3 and database == "openalex" else 25
                self.assertEqual(group, list(range(1, n+1)))
