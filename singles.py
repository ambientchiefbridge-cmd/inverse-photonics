"""Isolate and verify individual algebraic contrasts with a single optimal period."""
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess
import sys

# The standalone verifier runs in a fresh interpreter. Configure the dyadic
# unit before importing ANY module which captures nonzero enclosure constants.
# The finite Taylor tail bounds remain explicit at the higher precision.
if __name__ == "__main__":
    import enclose
    enclose.UNIT = 1 << 192
    enclose.ZERO, enclose.ONE, enclose.TWO = map(enclose.Box.ratio, range(3))

import band
from enclose import Box, Jet, ONE, TWO, UNIT
from rotation import code, identify
from design import material
from post import product, require
from polygon import norm2, neg

# m,n,k, starting decimal near the root, rational supporting slope.
TRIALS = (
    (1, 8, 6, "7.183248022081646", ".17"),
    (1, 13, 10, "8.612307842929825", ".04954"),
    (7, 30, 21, "2.6713094248136846", ".37413"),
    (10, 43, 30, "2.3841322473023085", ".308874"),
    (3, 23, 17, "6.46509045315903", ".27100338"),
    (3, 25, 19, "7.955418992806589", ".09212061352"),
    (2, 27, 21, "9.221001730052233", ".0201403570605"),
    (4, 31, 23, "6.6409948118934725", ".24002731995"),
    (4, 33, 25, "7.75805865932011", ".11165184289417"),
    (2, 37, 29, "9.656304136254832", ".00554815848712809269194"),
    (5, 38, 28, "6.32583775293225", ".29804748189414"),
    (5, 39, 29, "6.7476150647406135", ".22277150739426945545054"),
    (5, 41, 31, "7.641121774943297", ".12413307652120356222706"),
    (6, 41, 30, "5.994721555322836", ".32997647121165057053193"),
)


def residual(w, tick):
    """Exact sign of tr(F)^2 - 2^n (p^k q^(n-k)+p^(n-k) q^k)^2."""
    a, _, _, d = product(w, tick, UNIT)
    n, k = len(w), w.count("+")
    total = tick**k*UNIT**(n-k)+tick**(n-k)*UNIT**k
    return (a+d)**2-(1 << n)*total**2


def isolate(w, guess):
    x = F(guess)
    l, u = int((x-F(1, 10**10))*UNIT), int((x+F(1, 10**10))*UNIT)
    require(residual(w, l) < 0 < residual(w, u), "no increasing crossing")
    while u-l > 1:
        t = (l+u)//2
        if residual(w, t) > 0:
            u = t
        else:
            l = t
    require(residual(w, l) < 0 < residual(w, u), "unisolated root")
    return l, u


def geometry(r, spec):
    m, n, k, _, slope = spec
    w = code(m, n, k)
    parity = Jet(Box.ratio((-1)**m))
    a = r.sqrt()
    b = Jet(ONE)/a
    rt = Jet(TWO).sqrt()

    def step(s, v):
        x, y = v
        c, d = (b, a) if s == "+" else (a, b)
        return (c*x-y)/rt, (x+d*y)/rt

    v, z = (Jet(ONE), Jet(Box.ratio(0))), (Jet(Box.ratio(0)), Jet(ONE))
    for s in w:
        v, z = step(s, v), step(s, z)
    tr = parity*(v[0]+z[1])
    rho = Jet(ONE)
    for _ in range(2*k-n):
        rho = rho*a
    vec = z[0], parity*rho-v[0]
    length = norm2(vec).sqrt()
    vec = vec[0]/length, vec[1]/length
    f = F(slope)
    mu = Jet(Box.ratio(f.numerator, f.denominator))
    beta = Jet(Box.ratio(2*k-n, n))*(Jet(ONE)+mu)
    h = band.logjet(a)
    mult = {"+": band.expjet(h*(mu-beta)), "-": band.expjet(h*(-mu-beta))}
    vs, ws = [], []
    for s in w:
        vs.append(vec)
        alt = "-" if s == "+" else "+"
        ws.append(tuple(u*mult[alt] for u in step(alt, vec)))
        vec = tuple(u*mult[s] for u in step(s, vec))
    delta = tr-rho-Jet(ONE)/rho
    # The derivative is checked separately on the full box, not recentered.
    if r.d.lo > 0:
        require(delta.d.lo > 0, "root derivative inconclusive")
    return vs+list(map(neg, vs)), ws+list(map(neg, ws)), [tr-Jet(TWO), mu]


def check(spec):
    m, n, k = spec[:3]
    w = code(m, n, k)
    lo, hi = isolate(w, spec[3])
    require(identify(w, lo, UNIT) == (m, n, k), "turn mismatch")
    require(band.check(lo, hi, lambda r: geometry(r, spec)), "inconclusive polygon")
    return dict(m=m, n=n, k=k, slope=spec[-1], ratio_ticks=[lo, hi],
                signed=w, physical=material(w), rate=str(F(2*k-n, n)))


def eight_cell_polynomial(r):
    return r**6-7*r**5-r**4-2*r**3-r**2-7*r+1


def verify():
    for i in range(1, 10):
        a, _, _, d = product("++++++--", i, 1)
        require(a+d+16*(i**6+i**2) == -4*i*eight_cell_polynomial(i),
                "eight-cell polynomial identity")
    rows = [check(spec) for spec in TRIALS]
    l, u = (F(t, UNIT) for t in rows[0]["ratio_ticks"])
    require(7 < l < u < 8 and eight_cell_polynomial(l) < 0 < eight_cell_polynomial(u),
            "eight-cell root mismatch")
    return dict(ticks_per_unit=UNIT, examples=rows)


def replay():
    """Keep 192-bit and 96-bit fixed-point arithmetic in separate processes."""
    out = subprocess.check_output([sys.executable, "-B", str(Path(__file__).resolve())])
    data = json.loads(out)
    require(data["ticks_per_unit"] == 1 << 192 and len(data["examples"]) == len(TRIALS),
            "incomplete high precision replay")
    return data


if __name__ == "__main__":
    print(json.dumps(verify()))
