"""Additional intervals where one rational turn and two counts are exactly optimal."""
from band import cover, expjet, logjet
from enclose import Box, Jet, ONE, TWO
from polygon import neg, norm2
from rotation import code, identify
from post import require

# tenths of index ratio, winding m/n, smaller count, scale at left end
# in millionths, change in scale per unit index ratio in millionths.
BANDS = (
    (32, 34, 2, 9, 6, 1025500, -30000),
    (39, 47, 1, 5, 3, 1197600, 46400),
    (54, 57, 1, 6, 4, 1262700, 43000),
    (37, 37, 3, 14, 9, 1000856, 0),
    (82, 82, 1, 9, 6, 1068323, 0),
)


def geometry(r, spec):
    start, _, m, n, k, offset, slope = spec
    a = r.sqrt()

    def j(i, den=1):
        return Jet(Box.ratio(i, den))

    one, two = Jet(ONE), Jet(TWO)
    b, rt = one/a, two.sqrt()
    parity = j((-1)**m)
    words = [code(m, n, t) for t in (k, k+1)]

    def step(s, v):
        x, y = v
        c, d = (b, a) if s == "+" else (a, b)
        return (c*x-y)/rt, (x+d*y)/rt

    def initial(w):
        v, z = (one, j(0)), (j(0), one)
        for s in w:
            v, z = step(s, v), step(s, z)
        tr = parity*(v[0]+z[1])
        rho = (tr+(tr*tr-two*two).sqrt())/two
        u = z[0], parity*rho-v[0]
        length = norm2(u).sqrt()
        return logjet(rho), (u[0]/length, u[1]/length), [parity*t for t in v+z]

    L, p, first = initial(words[0])
    H, q, second = initial(words[1])
    X = (j(n-k-1)*L-j(n-k)*H)/j(n)
    Y = (j(k)*H-j(k+1)*L)/j(n)
    mult = {"+": expjet(X), "-": expjet(Y)}
    scale = j(offset, 10**6)+(r-j(start, 10))*j(slope, 10**6)
    vs, others = [], []
    for word, v in zip(words, (p, (q[0]*scale, q[1]*scale))):
        for s in word:
            alt = "-" if s == "+" else "+"
            vs.append(v)
            others.append(tuple(t*mult[alt] for t in step(alt, v)))
            v = tuple(t*mult[s] for t in step(s, v))
    h = logjet(a)
    conditions = [scale, L-H, H, L-j(2*k-n)*h, j(2*k+2-n)*h-H]+first+second
    return vs+list(map(neg, vs)), others+list(map(neg, others)), conditions


def certify(spec):
    lo, hi, m, n, k = spec[:5]
    for t in (k, k+1):
        require(identify(code(m, n, t), lo, 10) == (m, n, t), "turn at left endpoint")
    return cover(Box.ratio(lo, 10).lo, Box.ratio(hi, 10).hi, lambda r: geometry(r, spec))


if __name__ == "__main__":
    for spec in BANDS:
        cells = certify(spec)
        print(spec, len(cells), max(z[2] for z in cells), flush=True)
