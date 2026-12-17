"""Cover [1.8,10] by strict comparisons ruling out large supporting slopes."""
from enclose import Box, UNIT, ONE, TWO, ZERO, log_positive
from post import exponential, rounded_hull, hull, require
from fractions import Fraction as F

CUT = Box.ratio(7, 10)
START, STOP = F(9, 5), F(10)


def box(r):
    return Box.ratio(r.numerator, r.denominator)


def lower(r, h):
    """Use + or ++++-. Their absolute traces increase with contrast."""
    a = box(r).sqrt()
    z = a+ONE/a
    traces = [(1, z/TWO.sqrt()), (5, z*(box(r)+ONE/box(r))/(TWO*TWO.sqrt()))]
    best = ZERO
    for n, tr in traces:
        y = ZERO
        if tr.lo > 2*UNIT:
            y = log_positive((tr+(tr*tr-TWO*TWO).sqrt())/TWO)/(Box.ratio(n)*h)
        x = ONE if n == 1 else Box.ratio(3, 5)
        score = (y+CUT*x)/(ONE+CUT)
        if score.lo > best.lo:
            best = score
    return best


def weighted(h, slope, target):
    beta = target*(ONE+slope)
    result = []

    def exp_scaled(x):
        t = exponential(x/TWO)
        return t*t

    for s in (ONE, -ONE):
        z = s*slope-beta
        a = exp_scaled((z-s)*h)/TWO.sqrt()
        b = exp_scaled(z*h)/TWO.sqrt()
        d = exp_scaled((z+s)*h)/TWO.sqrt()
        result.append((a, -b, b, d))
    return result


def check(vs, mats):
    """Check a whole interval of matrices against the integer half-planes."""
    if len(vs) < 4 or hull(vs) != vs or len(mats) != 2:
        return False
    windows = []
    for m in mats:
        for x, y in vs:
            def term(t, i):
                return (t.lo*i, t.hi*i) if i >= 0 else (t.hi*i, t.lo*i)
            def coord(u, v):
                a, b = term(u, x)
                c, d = term(v, y)
                return a+c, b+d
            windows.append((coord(m[0], m[1]), coord(m[2], m[3])))
    for a, b in zip(vs, vs[1:]+vs[:1]):
        x, y = a[1]-b[1], b[0]-a[0]
        rhs = (x*a[0]+y*a[1])*UNIT
        if rhs >= 0 or any(x*i[x < 0]+y*j[y < 0] <= rhs for i, j in windows):
            return False
    return True


def certify(lo, hi):
    h = log_positive(Box(box(lo).lo, box(hi).hi))/TWO
    best = lower(lo, h)
    mu = Box.ratio(35 if hi <= 6 else 10 if hi <= 8 else 0, 100)
    mid = Box((h.lo+h.hi)//2, (h.lo+h.hi)//2)
    bound = Box(best.lo, best.lo)-Box.ratio(1, 1000)
    cap = Box.ratio(499 if hi <= 6 else 599, 1000)
    if cap.hi < bound.hi:
        bound = cap
    proposal = bound-Box.ratio(1, 250)
    require(proposal.lo > 0 and bound.hi < best.lo, "invalid slope comparison")
    if h.hi-h.lo > UNIT//12:
        return None
    maps = [tuple((t.lo+t.hi)//2 for t in m) for m in weighted(mid, mu, proposal)]
    try:
        vs, _ = rounded_hull(maps, 50)
    except ArithmeticError:
        return None
    if check(vs, weighted(h, mu, bound)):
        return (str(lo), str(hi), len(vs))
    return None


def prove():
    stack = [(F(8), STOP, 0), (F(6), F(8), 0), (START, F(6), 0)]
    cells = []
    while stack:
        lo, hi, depth = stack.pop()
        certificate = certify(lo, hi)
        if certificate:
            cells.append(certificate)
        else:
            require(depth < 14, f"large slope not excluded on {lo}..{hi}")
            mid = (lo+hi)/2
            stack.extend(((mid, hi, depth+1), (lo, mid, depth+1)))
    require(F(cells[0][0]) == START and F(cells[-1][1]) == STOP and
            all(x[1] == y[0] for x, y in zip(cells, cells[1:])), "nonadjacent cover")
    return cells


def barrier():
    """Above six exclude the 1/5 turn by one strict spectral inequality."""
    def logs(r):
        a = r.sqrt()
        z, d = (a+ONE/a)/TWO.sqrt(), r+ONE/r
        traces = z*(d-ONE), z*d/TWO, z*d*(d-Box.ratio(3))/TWO
        require(all(t.lo > 2*UNIT for t in traces), "nonhyperbolic barrier")
        return [log_positive((t+(t*t-TWO*TWO).sqrt())/TWO) for t in traces]

    # All three absolute traces increase since r >= 6.
    vals = [logs(Box.ratio(i, 16)) for i in range(96, 161)]
    gaps = [(Box.ratio(5)*v[2]-Box.ratio(3)*w[0]-Box.ratio(4)*w[1]).lo
            for v, w in zip(vals, vals[1:])]
    require(min(gaps) > 0, "1/5 barrier failed")
    return min(gaps)


if __name__ == "__main__":
    cells = prove()
    print(len(cells), max(t[2] for t in cells))
