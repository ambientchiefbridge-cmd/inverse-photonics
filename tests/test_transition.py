import json
import unittest
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import band
import critical
import design
import post
import transition
from enclose import Box, ONE, TWO, UNIT
from optics import IDENTITY, layer, product as multiply
from periods import physical, periodic_rates, trace_data
from polygon import geometry, norm2


def stored():
    return json.loads((Path(__file__).resolve().parents[1]/"results"/"transition.json")
                      .read_text(encoding="utf8"))


class TransitionTests(unittest.TestCase):
    def test_root_and_projectors(self):
        data = critical.check()
        a, b = (F(x, data["r_den"]) for x in data["r"])
        self.assertTrue(F("1.81762266032974784857360637526") < a < b <
                        F("1.81762266032974784857360637528"))
        for r in [Box.ratio(i, 1000) for i in (1817, 1818, 2000, 9000)]:
            a = r.sqrt()
            c, s = (a+ONE/a)/TWO, (a-ONE/a)/TWO
            d = (ONE+c*c).sqrt()
            e = c*c+s*d
            u, v = ONE/(e*e), ONE/(r*r)
            f = ((d+c+a)/(TWO*d))*(e/(TWO*a)).sqrt()
            vs, images = geometry(a, None)
            for i, j, x, y in [(0, 1, f*(ONE-v), v), (5, 6, ONE-u, u)]:
                for k in (0, 1):
                    err = images[i][k]-x*vs[j][k]-y*vs[j+1][k]
                    self.assertLessEqual(err.lo, 0)
                    self.assertGreaterEqual(err.hi, 0)
                    self.assertLess(err.hi-err.lo, 100000)
            if r.hi < 1818*UNIT//1000:
                self.assertLess(f.hi, UNIT)
            else:
                self.assertGreater(f.lo, UNIT)

    def test_exponential(self):
        with localcontext() as ctx:
            ctx.prec = 80
            for p in (-200, -109, -1, 0, 1, 109, 200):
                y = post.exponential(Box.ratio(p, 100))
                actual = F((Decimal(p)/100).exp())
                self.assertLessEqual(F(y.lo, UNIT), actual)
                self.assertGreaterEqual(F(y.hi, UNIT), actual)
        with self.assertRaises(ValueError):
            post.exponential(Box.ratio(201, 100))

    def test_exact_pair_rejects_bad_inputs(self):
        w = post.packet(3, 1), post.packet(4, 0)
        self.assertEqual(post.certify_exact(9, 4, w, Box.ratio(99425, 100000))[0], 84)
        with self.assertRaises(ArithmeticError):
            post.certify_exact(9, 4, w, ONE)
        with self.assertRaises(ArithmeticError):
            post.envelope(9, 4, *w[::-1])
        with self.assertRaises(ArithmeticError):
            post.envelope(9, 4, w[0], w[1].translate(str.maketrans("+-", "-+")))
        with self.assertRaises(ValueError):
            post.packet(3, -1)
        # The norm check is sensitive to premature fixed-point reciprocal underflow.
        u = post.eigenvector(post.packet(68, 19), 1817622661, 10**9)
        self.assertLessEqual(norm2(u).lo, UNIT)
        self.assertGreaterEqual(norm2(u).hi, UNIT)
        self.assertLess(norm2(u).hi-norm2(u).lo, 1000)

    def test_band(self):
        cells = band.cover()
        self.assertEqual(sum(y-x for x, y, _ in cells), UNIT//2)
        self.assertGreater(len(cells), 1)
        self.assertFalse(band.check(2*UNIT, 2*UNIT))
        self.assertEqual([design.material(w) for w in (post.R, post.T)],
                         ["HLHHLLHLLH", "HLHLLLHLHH"])

    def test_replay_integer_polygons_and_corruption(self):
        count = 0
        for c in stored()["cases"]:
            if c["exact_pair"]:
                continue
            maps = post.integer_maps(c["p"], c["q"], Box(*c["alpha"]), Box(*c["relaxed_beta"]))
            vs = [tuple(v) for v in c["integer_vertices"]]
            post.check_integer(vs, maps)
            count += 1
            if count == 1:
                with self.assertRaises(ArithmeticError):
                    post.check_integer(vs, [tuple(2*t for t in m) for m in maps])
                with self.assertRaises(ArithmeticError):
                    post.check_integer(vs[::-1], maps)
                with self.assertRaises(ArithmeticError):
                    post.rounded_hull(maps, 1)
        self.assertEqual(count, len(transition.TIGHT))

    def test_all_new_material_periods(self):
        data = stored()
        self.assertEqual(len(data["cases"]), 18)
        for case in data["cases"]:
            p, q = case["p"], case["q"]
            self.assertGreater(case["optimum"][0], case["old"][1])
            self.assertLess((case["optimum"][1]-case["optimum"][0])*10**17, UNIT)
            self.assertTrue(post.joined(*case["signs"], p, q))
            for signed, actual in zip(case["signs"], case["physical_periods"], strict=True):
                self.assertEqual(actual*(2 if len(signed) % 2 == 0 else 1), physical(signed*2))
                num, den = trace_data(signed, p, q)
                # Build the physical product directly, without any signed matrices.
                M = IDENTITY
                for ch in actual:
                    M = multiply(layer(F(p, q) if ch == "H" else F(1), True), M)
                a, b, c, d = M
                predicted = F(num, den)
                if len(signed) % 2:
                    predicted = (predicted-2)**2
                self.assertEqual(F((a+d)**2, a*d-b*c), predicted)

    def test_mixing_is_not_monotone(self):
        w, history = transition.refine(2, 1, 5, 1, 3)
        self.assertEqual(list(map(len, w)), [95, 128])
        self.assertEqual(len(history), 4)
        for a, b in zip(history, history[1:]):
            self.assertGreater(b["rate"][0], a["rate"][1])
        m = stored()["mixing_at_9_over_4"]
        self.assertGreater(m["grouped"][0], m["interleaved"][1])

    def test_large_contrast_boundary(self):
        for p in (9, 10):
            single = periodic_rates("+", p, 1)[1]
            mixed = periodic_rates("+"*8+"-"*8, p, 1)[1]
            if p == 9:
                self.assertGreater(mixed.lo, single.hi)
            else:
                self.assertGreater(single.lo, mixed.hi)
            self.assertEqual(trace_data("+-", p, 1)[0], 0)
        self.assertIsNone(post.projector("+", 2, 1))


class GeneralDesignTests(unittest.TestCase):
    def test_exact_column_pruning(self):
        for p, q in [(2, 1), (11, 5), (10, 1)]:
            for n in range(1, 10):
                seen = {}
                for tup in product("+-", repeat=n):
                    w = "".join(tup)
                    a, b, c, d = post.product(w, p, q)
                    key = abs(2*w.count("+")-len(w))
                    sq = F(q*a*a+p*c*c, q*(2*p*q)**n)
                    seen[key] = max(seen.get(key, 0), sq)
                self.assertEqual(seen, {k: v for k, (v, _) in
                                        design.column_maxima(p, q, n).items()})

    def test_general_bounds_contain_certified_optima(self):
        for p, q in [(9, 4), (4, 1), (2, 1)]:
            ref = next(t for t in stored()["cases"] if (t["p"], t["q"]) == (p, q))
            lo, hi, u, v, f = design.design(p, q, 17)
            self.assertTrue(0 < lo <= F(ref["optimum"][1], UNIT))
            self.assertTrue(F(ref["optimum"][0], UNIT) <= hi)
            self.assertTrue(0 <= f <= 1)
            self.assertTrue(post.joined(u, v, p, q))
        with self.assertRaises(ValueError):
            design.column_maxima(1, 1, 10)
        with self.assertRaises(ValueError):
            design.column_maxima(2, 1, 0)

    def test_diagonal(self):
        pts = [(F(0), F(1), "a"), (F(1), F(0), "b"), (F(1, 3), F(1, 10), "c")]
        self.assertEqual(design.diagonal(pts), (F(1, 2), "a", "b", F(1, 2)))
        self.assertEqual(design.diagonal(pts[:1])[0], 0)
        self.assertEqual(design.decimal(F(2, 3), True, 3), "0.667")
