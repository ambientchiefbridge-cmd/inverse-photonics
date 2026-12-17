from fractions import Fraction as F
from decimal import Decimal, localcontext
import unittest

from enclose import Box, Jet, ONE, UNIT, log_positive
import identities
from periods import counterexamples, predicted, periodic_rates
from polygon import prove, geometry, R_LIMIT, certify_cell, margin


class ProofTests(unittest.TestCase):
    def enclosed(self, value, interval):
        self.assertLessEqual(F(interval.lo,UNIT),value)
        self.assertGreaterEqual(F(interval.hi,UNIT),value)

    def test_outward_rounding(self):
        a = Box(-UNIT//3,UNIT//5)
        b = Box(UNIT//11,UNIT*8)
        for x in (F(a.lo,UNIT),0,F(a.hi,UNIT)):
            for y in (F(b.lo,UNIT),F(7,5),F(b.hi,UNIT)):
                for t,k in [(x+y,a+b),(x-y,a-b),(x*y,a*b),(x/y,a/b)]:
                    self.enclosed(t,k)
        self.assertLessEqual(b.sqrt().lo**2,b.lo*UNIT)
        self.assertGreaterEqual(b.sqrt().hi**2,b.hi*UNIT)
        with self.assertRaises(ValueError):
            _ = b/a
        with self.assertRaises(ValueError):
            _ = a.sqrt()

    def test_log_interval(self):
        with localcontext() as c:
            c.prec=70
            for p,q in [(1,1),(2,1),(1001,1000),(7,8),(3**220,5),(7,10**9)]:
                approx = F((Decimal(p)/Decimal(q)).ln())
                self.enclosed(approx,log_positive(Box.ratio(p,q)))

    def test_boundary_identities(self):
        identities.check()
        verts,images=geometry(Jet(ONE,ONE))
        for j in range(8):
            for i in range(16):
                slack=margin(verts,images,j,i)
                if (i+2)%16 in (j,j+1):
                    self.enclosed(0,slack.v)
                    self.assertGreater(slack.d.lo,0)
                else:
                    self.assertGreater(slack.v.lo,0)

    def test_coverage_and_bad_scale(self):
        cells = prove()
        self.assertEqual(cells[0][0],UNIT)
        p,q = R_LIMIT
        self.assertGreaterEqual(cells[-1][1]**2*q,UNIT**2*p)
        self.assertEqual(sum(hi-lo for lo,hi,_ in cells),cells[-1][1]-UNIT)
        t = Box.ratio(5,4)
        self.assertFalse(certify_cell(t.lo,t.hi,(1,2)))
        outside=Box.ratio(2).sqrt()
        self.assertFalse(certify_cell(outside.lo,outside.hi))

    def test_motif_limits(self):
        h,g,t = predicted(25,16)
        self.assertGreater(t.lo,UNIT*38//100)
        self.assertLess(t.hi,UNIT*39//100)
        x,y,_ = periodic_rates("++--",25,16)
        self.enclosed(0,x)
        self.enclosed(F(1,2),y)
        x,y,_ = periodic_rates("+++-",25,16)
        self.enclosed(F(1,2),x)
        self.assertLess(y.hi,t.lo)
        self.assertLess(g.hi,2*h.lo)
        p,q = R_LIMIT
        self.assertLess(periodic_rates("+++-"*89+"+++--"+"++--"*25,p,q)[1].hi,
                        predicted(p,q)[2].lo)

    def test_witness_search(self):
        from discovery import find_witness
        self.assertEqual(find_witness(909,500),(89,25,461))
        self.assertEqual(find_witness(2,1),(13,3,69))
        self.assertIsNone(find_witness(727,400))

    def test_counterexamples(self):
        cases = list(counterexamples())
        self.assertEqual([len(c[2]) for c in cases],[461,69])
        for p,q,w,x,y,t in cases:
            self.assertGreater(min(x.lo,y.lo),t.hi)
            self.assertGreater(F(p,q),F(*R_LIMIT))
