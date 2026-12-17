from fractions import Fraction as F
from itertools import product
from math import comb
import unittest

from optics import (Media, MATCHED, ASYMMETRIC, IDENTITY, layer, product as multiply,
                    response, fresnel, exhaustive, score)
from periods import physical, trace_data
from verify import A, B, rounded_design


def words(n):
    return map("".join,product("HL",repeat=n))


class OpticsTests(unittest.TestCase):
    def test_empty_interface(self):
        for media in (MATCHED,ASYMMETRIC):
            i,s = media.incident,media.substrate
            expected = ((i-s)/(i+s))**2
            self.assertEqual(response("",media),(expected,1-expected))
            self.assertEqual(fresnel("",media,True),(expected,1-expected))

    def test_reject_bad_inputs(self):
        for m in [(-1,2,1,1),(1,1,1,1),(1,2,0,1),(1,2,1,1.1)]:
            with self.assertRaises(ValueError):
                Media(*m)
        for f in response,fresnel:
            for w in ("a","H L","!"):
                with self.assertRaises(ValueError):
                    f(w)
        with self.assertRaises(ValueError):
            list(exhaustive(0))

    def test_quarter_wave_transform(self):
        for word in words(7):
            y = MATCHED.substrate
            for ch in word:
                y = MATCHED.index(ch)**2/y
            self.assertEqual(response(word)[0], ((MATCHED.incident-y)/(MATCHED.incident+y))**2)
            d = abs(sum((1 if ch=="H" else -1)*(-1)**i for i,ch in enumerate(word)))
            z = (MATCHED.high/MATCHED.low)**d
            self.assertEqual(response(word)[0],((z-1)/(z+1))**2)

    def test_independent_fresnel_and_reversal(self):
        for n in range(1,9):
            for w in words(n):
                for m in (MATCHED,ASYMMETRIC):
                    other = Media(m.low,m.high,m.substrate,m.incident)
                    for long in (False,True):
                        actual = response(w,m,long)
                        self.assertEqual(actual,fresnel(w,m,long))
                        self.assertEqual(actual,response(w[::-1],other,long))
                        self.assertEqual(sum(actual),1)

    def test_all_ties_and_no_symmetry_pruning(self):
        for n,best,ties,count in exhaustive(9,MATCHED):
            independent = {w:min(fresnel(w,long=l)[0] for l in (False,True))
                           for w in words(n)}
            self.assertEqual(len(independent),count)
            self.assertEqual(max(independent.values()),best)
            self.assertEqual(set(ties),{w for w in independent if independent[w]==best})

    def test_exact_pattern_order(self):
        checked = 0
        for r in [F(101,100),F(5,4),F(3,2),F(3)]:
            m = Media(1,r*r,r,r)
            for n in range(1,10):
                for k in range(n+1):
                    group = A*k + B*(n-k)
                    sr,lr = [response(group,m,i)[0] for i in (False,True)]
                    count = 0
                    for bits in product((A,B),repeat=n):
                        if bits.count(A)!=k:
                            continue
                        word = "".join(bits)
                        self.assertEqual(response(word,m)[0],sr)
                        if word!=group:
                            self.assertLess(response(word,m,True)[0],lr)
                        count += 1
                    checked += count
                    self.assertEqual(count,comb(n,k))
        self.assertEqual(checked,4088)

    def test_bottleneck_and_port_controls(self):
        self.assertEqual(score(A+B),score(B+A))
        high = Media(MATCHED.low,MATCHED.high,F(5,2),F(5,2))
        self.assertGreater(response(A+B,MATCHED,True)[0],response(B+A,MATCHED,True)[0])
        self.assertLess(response(A+B,high,True)[0],response(B+A,high,True)[0])
        self.assertLess(score(rounded_design(3)),score(A*3))
        self.assertLess(score(rounded_design(5),ASYMMETRIC),
                        score("HHLHHHLHHHLHHLLHLLLH",ASYMMETRIC))

    def test_period_trace_in_physical_coordinates(self):
        # Doubled sign word. The global frame returns up to a scalar sign.
        for p,q in [(25,16),(909,500),(2,1)]:
            for signed in ["+","++--","+++-","-++-+","+++-"*89+"+++--"+"++--"*25]:
                n,d = trace_data(signed,p,q)
                M = IDENTITY
                for s in physical(signed+signed):
                    M=multiply(layer(F(p,q) if s=="H" else F(1),True),M)
                a,b,c,e=M
                self.assertEqual(F((a+e)**2,a*e-b*c),(F(n,d)-2)**2)
