"""Any rational contrast. Print a certified interval and a two-run design."""
import argparse
from fractions import Fraction as F

from enclose import Box, UNIT, TWO, log_positive
from periods import periodic_rates, physical, predicted
from post import apply, hull, matrices, orientation, require, joined


def frame(word):
    return word if 2*word.count("+") >= len(word) else word.translate(str.maketrans("+-", "-+"))


def column_maxima(p, q, n):
    """Maximum squared first-column norm at each |d|, and an attaining word.

    Reflection of all signs exchanges the two column norms. Work with the
    integer representatives throughout. Retain an actual sign path per point.
    """
    if not p > q > 0 or n < 1:
        raise ValueError("require p > q > 0 and n >= 1")
    mats = matrices(p, q)
    levels = {0: {(1, 0): ""}}
    for _ in range(n):
        new = {}
        for d, pts in levels.items():
            for s, m in mats.items():
                dest = new.setdefault(d+(1 if s == "+" else -1), {})
                for v, word in pts.items():
                    dest[apply(m, v)] = word+s
        for key, pts in new.items():
            if len(pts) > 2:
                new[key] = {v: pts[v] for v in hull(pts)}
        levels = new
    result = {}
    for d, pts in levels.items():
        val, w = max((q*x*x+p*y*y, w) for (x, y), w in pts.items())
        if abs(d) not in result or val > result[abs(d)][0]:
            result[abs(d)] = val, w
    return {k: (F(v, q*(2*p*q)**n), w) for k, (v, w) in result.items()}


def diagonal(points):
    """Maximum min(x,y) on a convex hull, using exact rational endpoints."""
    by_x = {}
    for x, y, word in points:
        if x not in by_x or y > by_x[x][1]:
            by_x[x] = (x, y, word)
    chain = []
    for x in sorted(by_x):
        t = by_x[x]
        while len(chain) > 1 and orientation(chain[-2], chain[-1], t) >= 0:
            chain.pop()
        chain.append(t)
    # A single vertex or a segment crossing the diagonal suffices.
    choices = [(min(x, y), w, w, F(1)) for x, y, w in chain]
    for (x, y, u), (X, Y, v) in zip(chain, chain[1:]):
        if (x-y)*(X-Y) < 0:
            f = (X-Y)/((X-Y)-(x-y))
            choices.append((f*x+(1-f)*X, u, v, f))
    return max(choices)


def design(p, q, n):
    h = predicted(p, q)[0]
    above, below = [], []
    for d, (sq, word) in column_maxima(p, q, n).items():
        # ||M|| <= sqrt(2) max column norm at this |d|.
        require(sq >= 1, "column symmetry lost")
        top = log_positive(TWO*Box.ratio(sq.numerator, sq.denominator))/(Box.ratio(2*n)*h)
        above.append((F(d, n), F(top.hi, UNIT), word))
        for suffix in ("", "+", "-"):
            w = frame(word+suffix)
            _, y, _ = periodic_rates(w, p, q)
            x = F(2*w.count("+")-len(w), len(w))
            below.append((x, F(y.lo, UNIT), w))
    bound = diagonal(above)[0]
    lo, a, b, fraction = diagonal(below)
    require(lo <= bound, "inverted design interval")
    # Use a phase with nonzero overlap. All cyclic rotations keep their rates.
    for i in range(len(a)):
        u = a[i:]+a[:i]
        if joined(u, b, p, q):
            return lo, bound, u, b, fraction
    for i in range(1, len(b)):
        v = b[i:]+b[:i]
        if joined(a, v, p, q):
            return lo, bound, a, v, fraction
    raise ArithmeticError("no phase overlap resolved at this precision")


def material(w):
    return physical(w if len(w) % 2 == 0 else w+w)


def decimal(x, upper=False, digits=12):
    scale = 10**digits
    n = -((-x*scale)//1) if upper else (x*scale)//1
    return f"{n//scale}.{n%scale:0{digits}d}"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ("p", "q", "n"):
        ap.add_argument(arg, type=int)
    args = ap.parse_args()
    lo, hi, a, b, f = design(args.p, args.q, args.n)
    print("Normalized limiting rate in", f"[{decimal(lo)}, {decimal(hi, True)}]")
    print("First run, fraction of all cells", f, f"(~{float(f):.6f})")
    print("Physical periods, substrate first", material(a), material(b))
    print("Use two long runs with this cell allocation. Their junction was checked.")
