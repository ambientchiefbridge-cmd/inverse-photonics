"""Cross-check exact cut identities, their local comparison and phase-zero slices."""
from fractions import Fraction as F
import json
from pathlib import Path
import unittest

import alignment
import aperiodic
from enclose import Box, UNIT
from periods import physical
from transition import TIGHT


ROOT = Path(__file__).resolve().parents[1]


class Irrational(unittest.TestCase):
    def test_all_ten_independent_phase_codes(self):
        periods = json.loads((ROOT/"results"/"transition.json").read_text())["cases"]
        rows = [c for c in periods if not c["exact_pair"]]
        self.assertEqual(len(rows), 10)
        for case, (p, q, _, j, _) in zip(rows, TIGHT):
            self.assertEqual((p, q), (case["p"], case["q"]))
            cert = aperiodic.certificate(2*p, 2*q)
            self.assertEqual(cert["wraps"], j)
            d, r = cert["distance"], cert["radius"]
            self.assertEqual(d, 4*j+3)
            self.assertGreater(min(cert["improvement_ticks"]), UNIT//10**13)
            self.assertEqual(cert["context"].count("?"), 2)
            lo, hi = map(F, cert["aligned_turn"])
            for t, omega in zip(case["optimum"], (lo, hi)):
                f = F(UNIT+t, 2*UNIT)
                self.assertEqual(d*omega, j+f)
                # Direct modular code, including negative indices in the context.
                def direct(i):
                    return "+" if (i*omega) % 1 < f else "-"
                w = "".join(direct(i) for i in range(-r, r+d+1))
                self.assertEqual(w, cert["context"].replace("?", "+", 1).replace("?", "-"))
                for offset in (0, 1, 1234567, cert["prefix"]-100):
                    expected = "".join(direct(i) for i in range(offset, offset+100))
                    signs, cells = aperiodic.slice_at(cert, offset, 100)
                    self.assertEqual(signs, expected)
                    self.assertEqual(cells, physical("+"*(offset % 2)+expected)[offset % 2:])
                    self.assertLess(abs(signs.count("+")-100*f), d)
            with self.assertRaises(ValueError):
                aperiodic.slice_at(cert, cert["prefix"], 1)

    def test_contrast_two(self):
        cert = aperiodic.certificate(2, 1)
        self.assertEqual(cert["prefix"], 1276389723)
        self.assertEqual(aperiodic.slice_at(cert, 0, 32)[1],
                         "HLHHLLHHLLHLLLHLLLHLLLHLLLHLLLHL")
        for p, q in [(1, 1), (1, -1), (4, 1), (9, 4)]:
            with self.assertRaises(ValueError):
                aperiodic.certificate(p, q)
        with self.assertRaises(ArithmeticError):
            aperiodic.slice_at(dict(cert, aligned_turn=["1/5", "1/4"]), 0, 30)

    def test_comparison_and_bad_inputs(self):
        cert = aperiodic.certificate(2, 1)
        w = cert["context"]
        target = w.replace("?", "-", 1).replace("?", "+")
        mu = Box(*cert["slope_ticks"])
        for i, s in enumerate("+-"):
            source = w.replace("?", s)
            ticks = alignment.improvement(source, target, 2, 1, mu)
            self.assertEqual(ticks, cert["improvement_ticks"][i])
            self.assertGreater(ticks, F("0.00018")*UNIT)
            with self.assertRaises(ArithmeticError):
                alignment.improvement(target, source, 2, 1, mu)
        with self.assertRaises(ArithmeticError):
            alignment.improvement(target, target, 2, 1, mu)
        with self.assertRaises(ArithmeticError):
            alignment.context(F(1, 5), F(1, 4), F(2, 3), F(3, 4), 7, 260)
        with self.assertRaises(ArithmeticError):
            alignment.improvement(w.replace("?", "-"), target, 2, 1, Box.ratio(0))
