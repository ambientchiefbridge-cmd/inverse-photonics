from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
from math import gcd
import unittest

import angular
import classify
import optics
import parity
import rotation
import singles
import slope
from circle_check import farey
from design import material
from enclose import Box, ONE, UNIT, ZERO
from optics import response, fresnel, Media
from post import product as matrix, integer_maps, envelope, certify_exact
from plateaus import BANDS
from transition import EXACT, TIGHT


ROOT = Path(__file__).resolve().parents[1]


def stored(file):
    return json.loads((ROOT/"results"/file).read_text())


class Codes(unittest.TestCase):
    def test_turn_lift_and_phase(self):
        for r in (2, 4, 8):
            for n in range(1, 9):
                for signs in product("+-", repeat=n):
                    word = "".join(signs)
                    a = rotation.turns(word, r, 1)
                    self.assertEqual(a, rotation.turns(word[1:]+word[0], r, 1))
                    self.assertEqual(a, rotation.turns(word[::-1], r, 1))
                    if a is not None:
                        self.assertEqual(2*a, rotation.turns(word*2, r, 1))
        # Two circular orders can give the same five-letter word. Only
        # the winding on the actual eigenline chooses the right one.
        w = rotation.code(2, 5, 4)
        self.assertIn(w, "++++-"*2)
        self.assertEqual(rotation.identify(w, 4, 1), (1, 5, 4))
        self.assertEqual(rotation.floor_turn("++--", 2, 1), 1)
        with self.assertRaises(ValueError):
            rotation.code(2, 4, 3)
        with self.assertRaises(ValueError):
            rotation.floor_turn("+?", 2, 1)
        with self.assertRaises(ArithmeticError):
            rotation.identify("+-", 2, 1)

    def test_rational_phase_mixture(self):
        for n in range(4, 24):
            for m in range(1, (n+3)//4):
                if gcd(m, n) != 1:
                    continue
                k = (7*n)//10
                patterns = [rotation.code(m, n, j) for j in (k, k+1)]
                counts = [0, 0]
                for z in range(5*n):
                    w = "".join("+" if (z+5*m*i) % (5*n) < 5*k+2 else "-" for i in range(n))
                    index = w.count("+")-k
                    self.assertIn(w, patterns[index]*2)
                    counts[index] += 1
                self.assertEqual(counts, [3*n, 2*n])

    def test_reduced_window_language(self):
        n = 10
        words = rotation.factors(n)
        self.assertEqual(len(words), 504)
        direct = set()
        for d in range(1, 18):
            for m in range(d//2+1):
                for k in range(d+1):
                    for t in range(d):
                        w = "".join("+" if (t+i*m) % d < k else "-" for i in range(n))
                        direct.add(w)
        self.assertEqual(words, direct)
        self.assertEqual(rotation.code(4, 11, 6)[:10], "++-++-+--+")

    def test_selector_and_new_examples(self):
        for start, end, m, n, k, offset, _ in BANDS:
            a, b = rotation.code(m, n, k), rotation.code(m, n, k+1)
            val = rotation.best(start, 10, n)
            self.assertEqual(val[1:5], (m, n, k, k+1))
            self.assertEqual(certify_exact(start, 10, [a, b], Box.ratio(offset, 10**6))[0],
                             4*n)
            rate = envelope(start, 10, a, b)[2]
            self.assertLessEqual(val[0], F(rate.hi, UNIT))
            self.assertGreater(val[0], F(rate.lo, UNIT)-F(1, 10**20))
            for w in a, b:
                medium = Media(1, F(start, 10), 1, F(3, 2))
                for long in (True, False):
                    self.assertEqual(response(material(w), medium, long),
                                     fresnel(material(w), medium, long))

    def test_general_enclosures(self):
        for p, q, exact, expected in [(9, 4, F(5, 21), F("0.39296860403998808")),
                                     (11, 2, F(1, 6), F("0.45042417895212317"))]:
            (l, u), (x, y), _, _ = classify.classify(p, q, 15, 10)
            self.assertTrue(x <= exact <= y)
            self.assertTrue(l-F(1, 10**15) <= expected <= u)
        for p, q, n in [(1, 1, 10), (9, 5, 10), (10, 1, 10), (2, 1, 1)]:
            with self.assertRaises(ValueError):
                classify.classify(p, q, n, 10)


class Certificates(unittest.TestCase):
    def test_single_period_roots_in_physical_coordinates(self):
        # Use the actual optical characteristic matrices at both wavelengths.
        # Comparing tr^2 / det works even when the signed period was doubled.
        def squared_trace(w, r, long):
            mat = optics.IDENTITY
            for ch in w:
                mat = optics.product(optics.layer(r if ch == "H" else 1, long), mat)
            a, b, c, d = mat
            return F((a+d)**2, a*d-b*c)

        data = stored("singles.json")
        den = data["ticks_per_unit"]
        self.assertEqual(den, 1 << 192)
        rows = data["examples"]
        self.assertEqual(len(rows), 14)
        prev = F(19, 10)
        for row in sorted(rows, key=lambda r: r["ratio_ticks"]):
            lo, hi = row["ratio_ticks"]
            self.assertTrue(prev < F(lo, den) < F(hi, den) < F(98, 10))
            self.assertEqual(hi-lo, 1)
            prev = F(hi, den)
            w = row["physical"]
            self.assertEqual(w, material(row["signed"]))
            m, n, k = (row[key] for key in ("m", "n", "k"))
            self.assertEqual(F(row["rate"]), F(2*k-n, n))
            for tick, sign in [(lo, -1), (hi, 1)]:
                r = F(tick, den)
                self.assertEqual(rotation.identify(row["signed"], tick, den), (m, n, k))
                gap = squared_trace(w, r, True)-squared_trace(w, r, False)
                self.assertGreater(sign*gap, 0)
                if n == 8:
                    self.assertEqual(w, "HLHLHLLH")
                    self.assertGreater(sign*singles.eight_cell_polynomial(r), 0)

    def test_balancing_does_not_certify_wrong_slope(self):
        with self.assertRaisesRegex(ArithmeticError, "inconclusive polygon"):
            singles.check((*singles.TRIALS[0][:-1], ".01"))
    def test_global_slope_and_rejection(self):
        cover = slope.prove()
        self.assertEqual(len(cover), 160)
        self.assertEqual(sum(F(t[1])-F(t[0]) for t in cover), F(41, 5))
        self.assertTrue(any(F(x[1]) == 6 for x in cover))
        self.assertGreater(slope.barrier(), 0)
        diamond = [(-1, 0), (0, -1), (1, 0), (0, 1)]
        m = [(ONE, ZERO, ZERO, ONE)]*2
        self.assertFalse(slope.check(diamond, m))
        self.assertFalse(slope.check(diamond, m[:1]))
        m = [(Box.ratio(1, 2), ZERO, ZERO, Box.ratio(1, 2))]*2
        self.assertTrue(slope.check(diamond, m))

    def test_parity_for_mixed_run_lengths(self):
        parity.identities()
        # Direct valuations of unscaled integer trace. Includes rational
        # even numerators with odd denominator and several unequal run lengths.
        for p, q in [(2, 1), (4, 1), (8, 3), (16, 5)]:
            for ls in product([(2, 1), (3, 2), (4, 3), (8, 1)], repeat=3):
                w = "".join("+"*i+"-"*j for i, j in ls)
                a, b, c, d = matrix(w, p, q)
                v = abs(a+d)
                expected = 3*(1+(p.bit_length()-1))+sum(j >= 2 for _, j in ls)
                self.assertEqual(v & -v, 1 << expected)

    def test_support_and_probability(self):
        case = next(c for c in stored("transition.json")["cases"] if (c["p"], c["q"]) == (2, 1))
        vs = list(map(tuple, case["integer_vertices"]))
        maps = integer_maps(2, 1, Box(*case["alpha"]), Box(*case["relaxed_beta"]))
        w = "-++--++-"
        got = angular.norm_bound(vs, w, 2, 1, maps)
        self.assertLess(got, F("0.99982"))
        for x, y in [(1, 1), (4729, -32), (-3, 0), (1, -101)]:
            maximum = max(x*a+y*b for a, b in vs)
            for i in range(0, len(vs), 5):
                self.assertEqual(angular.support(vs, x, y, i)[0], maximum)
        possible, tests = angular.enclose(case, 1)
        lo, hi = possible[0]
        self.assertTrue(F("0.2421414294010261") < lo <= hi < F("0.242141429401048"))
        self.assertEqual(len(tests), 5)
        a, b, c = farey(lo, hi)
        self.assertEqual(b.denominator, 9288394)
        self.assertLess(a, lo)
        self.assertGreater(c, hi)
        self.assertEqual(a.denominator+c.denominator, b.denominator)

    def test_open_cuts_preserve_endpoints(self):
        self.assertEqual(angular.subtract([(0, 1)], (0, 1)), [(0, 0), (1, 1)])
        self.assertEqual(angular.subtract([(0, 1)], (-1, 2)), [])
        # For ++++ with no wrap the common phase interval has length f-3w.
        cut = angular.exclude("++++", [0]*4, F(7, 10), F(71, 100), F(1, 10))
        self.assertEqual(cut[1], F(1, 5))
        with self.assertRaises(ArithmeticError):
            angular.exclude("++", [0], F(1, 2), F(2, 3), 0)

    def test_saved_turns_and_reversal(self):
        data = stored("circle.json")["rotations"]
        self.assertEqual(len(data), len(EXACT)+len(TIGHT))
        for p, q, *_ in TIGHT:
            c = data[str(F(p, q))]
            m, n, _ = c["first"]
            M, N, _ = c["second"]
            self.assertNotEqual(m*N, M*n)
            lo, hi = map(F, c["turn_interval"])
            a, b, d = map(F, c["farey"])
            self.assertTrue(a < lo <= b <= hi < d)
            self.assertEqual(d.numerator*a.denominator-d.denominator*a.numerator, 1)
        self.assertLess(F(data["2"]["turn_interval"][1]),
                        F(data["21/10"]["turn_interval"][0]))
