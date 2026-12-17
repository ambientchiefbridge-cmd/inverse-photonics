"""Exclude misaligned arc endpoints by a local comparison in every extremal norm."""
from fractions import Fraction as F

from enclose import UNIT, Box, ONE
from periods import periodic_rates, predicted
from post import exponential, product, require


def slope(case):
    p, q = case["p"], case["q"]
    x, y, _ = periodic_rates(case["signs"][0], p, q)
    X, Y, _ = periodic_rates(case["signs"][1], p, q)
    t = Box(*case["optimum"])
    require(x.hi < t.lo and t.hi < X.lo, "missing bracketing signs")
    mu = Box(((y-t)/(t-x)).lo, ((t-Y)/(X-t)).hi)
    require(0 < mu.lo <= mu.hi < Box.ratio(7, 10).lo, "bad supporting slope")
    return mu


def context(lo, hi, f_lo, f_hi, d, radius):
    """Fixed neighborhood of phase zero, with two unknown cut letters."""
    def letter(i):
        if i in (0, d):
            return "?"
        a, b = sorted([i*lo, i*hi])
        offset = a//1
        require(a > offset and b < offset+1, "possible wrap")
        if b < offset+f_lo:
            return "+"
        require(a > offset+f_hi, "other possible cut")
        return "-"
    return "".join(map(letter, range(-radius, d+radius+1)))


def improvement(source, target, p, q, mu):
    """Strict lower gap in norm if the source were calibrated. All ratios exact."""
    require(len(source) == len(target) and 10*q >= p > q > 0, "bad comparison")
    A, B = product(source, p, q), product(target, p, q)
    i = max(range(4), key=lambda t: abs(A[t]))
    scale = F(B[i], A[i])
    error = F(max(abs(x*A[i]-y*B[i]) for x, y in zip(B, A)), A[i]**2)
    # In integer coordinates a Barabanov norm has eccentricity below 100.
    # The Euclidean norm of an error matrix is at most twice its largest entry.
    gain = scale-2*100**2*error
    require(gain > 0, "inconclusive projective comparison")
    h = predicted(p, q)[0]
    diff = 2*(target.count("+")-source.count("+"))
    weight = exponential(h*mu*Box.ratio(diff))
    ticks = (gain*weight.lo)//1-UNIT
    require(ticks > 0, "replacement not proved strictly better")
    return ticks


def check(case, lo, hi, j, radius=260):
    """Prove f = d*omega - j, forcing irrationality at rational contrast."""
    d = 4*j+3
    p, q = case["p"], case["q"]
    f_lo, f_hi = (F(t+UNIT, 2*UNIT) for t in case["optimum"])
    require(0 < lo <= hi < F(1, 4) and 0 < d*lo-j <= d*hi-j < 1,
            "uncertain integer part")
    word = context(lo, hi, f_lo, f_hi, d, radius)
    target = word.replace("?", "-", 1).replace("?", "+")
    mu = slope(case)
    gaps = [improvement(word.replace("?", s), target, p, q, mu) for s in "+-"]
    left, right = (f_lo+j)/d, (f_hi+j)/d
    require(lo <= left <= right <= hi, "inconsistent aligned turn")
    return dict(distance=d, wraps=j, radius=radius, context=word,
                slope_ticks=[mu.lo, mu.hi], improvement_ticks=gaps,
                aligned_turn=[str(left), str(right)])
