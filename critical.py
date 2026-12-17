"""Algebraic transition and the last sliver of the continuous upper bound."""
from fractions import Fraction as F
from math import comb
from enclose import Box, Jet, ONE, TWO, UNIT, log_positive
from identities import mul, plus, scale
from polygon import R_LIMIT, geometry, inside_bounds, margin

# Ascending powers, variable a = sqrt(r).
POLY = (-1, 1, -12, 10, -38, 26, -13, 10, -1, 1)
DIGITS = 30


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def monomial(k):
    return {(k, 0): F(1)}


def identities():
    """Check the projector formulae and elimination, without root rounding."""
    one, a, inv = map(monomial, (0, 1, -1))
    D = {(0, 1): F(1)}
    C = scale(plus(a, inv), F(1, 2))
    S = scale(plus(a, scale(inv, -1)), F(1, 2))
    E = plus(mul(C, C), mul(S, D))
    # (-U_- U_+^3)^T applied to the Q left eigenvector.
    x0, y0 = plus(D, C), monomial(2)
    x, y = x0, y0
    for s in "-+++":
        u, v = (inv, a) if s == "+" else (a, inv)
        x, y = plus(mul(u, x), y), plus(scale(x, -1), mul(v, y))
    require((x, y) == (scale(mul(E, x0), -4), scale(mul(E, y0), -4)),
            "Q left eigenvector")
    # l_P [[1/a,-1],[1,a]] (a,(D-C)/a)^T = E/a.
    z = mul(inv, plus(D, scale(C, -1)))
    x = plus(one, scale(z, -1))
    y = plus(a, mul(a, z))
    require(plus(mul(inv, x), y) == scale(mul(inv, E), 2), "P projection")
    # f^2 - 1 = K/(8 a^2 D^2), K = A + B D.
    A = {(i, 0): F(v) for i, v in enumerate((-2, 1, -12, 4, -2, 1))}
    B = scale(plus(monomial(4), monomial(2)), 2)
    K = plus(A, mul(B, D))
    t = plus(plus(D, C), a)
    require(plus(mul(mul(t, t), E), scale(mul(a, mul(D, D)), -8)) == mul(inv, K),
            "gain equation")
    prod = mul(K, plus(A, scale(mul(B, D), -1)))
    require(prod == {(i, 0): F(-4*v) for i, v in enumerate(POLY)}, "elimination")
    shift = [sum(comb(i, j)*v for i, v in enumerate(POLY) if i >= j)
             for j in range(len(POLY))]
    require(shift == [-17, -22, 73, 236, 303, 228, 113, 38, 8, 1],
            "Descartes sign check")
    return shift


def polynomial(t):
    y = 0
    for c in reversed(POLY):
        y = y*t+c
    return y


def isolate():
    den = 10**DIGITS
    lo, hi = den, 2*den
    while hi-lo > 1:
        mid = (lo+hi)//2
        if polynomial(F(mid, den)) > 0:
            hi = mid
        else:
            lo = mid
    x, y = F(lo, den), F(hi, den)
    require(polynomial(x) < 0 < polynomial(y), "isolation failed")
    require(F(*R_LIMIT) < x*x < y*y < F(909, 500), "root outside cover")
    return lo, hi, den


def check_sliver(lo, hi):
    vs, ws = geometry(Box(lo, hi), None)
    if not inside_bounds(vs):
        return False
    # Exactly these two images (and their negatives) have explicit
    # nonnegative decompositions. All other alternate images are strict.
    for i in range(16):
        if i % 8 not in (0, 5):
            if any(margin(vs, ws, j, i).lo <= 0 for j in range(8)):
                return False
    return True


def extend():
    lower, upper = Box.ratio(*R_LIMIT).sqrt().lo, Box.ratio(909, 500).sqrt().hi
    todo = [(lower, upper)]
    cover = []
    while todo:
        lo, hi = todo.pop()
        if check_sliver(lo, hi):
            cover.append([lo, hi])
        else:
            mid = (lo+hi)//2
            require(lo < mid < hi, "sliver certificate failed")
            todo.extend([(mid, hi), (lo, mid)])
    require(cover[0][0] == lower and cover[-1][1] == upper and
            all(a[1] == b[0] for a, b in zip(cover, cover[1:])), "coverage gap")
    return cover


def onset(lo, hi, den):
    """Bound the linear coefficient in (r-r*)/log(1/(r-r*))."""
    r = Jet(Box(Box.ratio(lo**2, den**2).lo, Box.ratio(hi**2, den**2).hi), ONE)
    a = r.sqrt()
    one, two = Jet(ONE), Jet(TWO)
    c, s = (a+one/a)/two, (a-one/a)/two
    d = (one+c*c).sqrt()
    e = c*c+s*d
    f = (d+c+a)/(two*d)*(e/(two*a)).sqrt()
    alpha = ONE-log_positive(e.v)/log_positive(r.v)
    t = ONE/(TWO*(ONE+alpha))
    coeff = (ONE-TWO*t)/(ONE+alpha)*(f.d/f.v)
    require(f.v.lo <= UNIT <= f.v.hi and f.d.lo > 0, "non-simple crossing")
    require(26641*UNIT < coeff.lo*10**6 < coeff.hi*10**6 < 26642*UNIT,
            "onset coefficient")
    return [coeff.lo, coeff.hi]


def check():
    shift = identities()
    lo, hi, den = isolate()
    cover = extend()
    return dict(polynomial_ascending=POLY, shifted=shift, a=[lo, hi], r=[lo*lo, hi*hi],
                onset_coefficient=onset(lo, hi, den),
                a_den=den, r_den=den**2, ticks_per_unit=UNIT, sliver_a_cover=cover)


if __name__ == "__main__":
    print(check())
