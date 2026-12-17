"""The continuous high-contrast example, using the two five-sign cycles."""
from enclose import Box, Jet, UNIT, ONE, TWO, log_positive
from polygon import sub, cross, norm2, neg
from post import R, T, exponential, require, hull


def logjet(u):
    return Jet(log_positive(u.v), u.d/u.v)


def expjet(u):
    e = exponential(u.v)
    return Jet(e, e*u.d)


def geometry(r):
    one, two = Jet(ONE), Jet(TWO)
    a = r.sqrt()
    b = one/a
    rt = two.sqrt()

    def step(s, v):
        x, y = v
        c, d = (b, a) if s == "+" else (a, b)
        return (c*x-y)/rt, (x+d*y)/rt

    def initial(w):
        v, z = (one, Jet(Box.ratio(0))), (Jet(Box.ratio(0)), one)
        for s in w:
            v, z = step(s, v), step(s, z)
        tr = -(v[0]+z[1])
        rho = (tr+(tr*tr-two*two).sqrt())/two
        u = (z[0], -rho-v[0])
        n = norm2(u).sqrt()
        return rho, (u[0]/n, u[1]/n), [-v[0], -v[1], -z[0], -z[1]]

    low, p, first = initial(R)
    high, q, second = initial(T)
    # Signed products both have negative trace. At the common supporting line
    # their two scalar multipliers are exactly the reciprocals of the radii.
    L, H = logjet(low), logjet(high)
    X = (L-two*H)/Jet(Box.ratio(5))
    Y = -H-Jet(Box.ratio(4))*X
    fac = {"+": expjet(X), "-": expjet(Y)}
    scale = Jet(Box.ratio(6, 5))+(r-Jet(Box.ratio(4)))/Jet(Box.ratio(20))
    vs, others = [], []
    for word, v in ((R, p), (T, (scale*q[0], scale*q[1]))):
        for s in word:
            alt = "-" if s == "+" else "+"
            vs.append(v)
            others.append(tuple(t*fac[alt] for t in step(alt, v)))
            v = tuple(t*fac[s] for t in step(s, v))
    conditions = [low-high, high-one, low-a, a*r-high]+first+second
    return vs+list(map(neg, vs)), others+list(map(neg, others)), conditions


def check(lo, hi, construct=geometry):
    try:
        m = (lo+hi)//2
        radius = Box(lo-m, hi-m)
        vs, ws, cond = construct(Jet(Box(lo, hi), ONE))
        vs0, ws0, cond0 = construct(Jet(Box(m, m)))

        def positive(a, b):
            return a.v.lo > 0 or (b.v+a.d*radius).lo > 0

        if not all(positive(a, b) for a, b in zip(cond, cond0)):
            return False
        centers = {tuple(t.v.lo+t.v.hi for t in v): i for i, v in enumerate(vs0)}
        order = [centers[p] for p in hull(centers)]
        n = len(vs)
        half = n//2
        if n < 4 or n % 2 or len(order) != n:
            return False
        # Central symmetry allows skipping the opposite edge after checking its index.
        if any((i+half) % n != j for i, j in zip(order, order[half:])):
            return False
        for i, k in zip(order[:half], order[1:half+1]):
            v, v0 = vs[i], vs0[i]
            e, e0 = sub(vs[k], v), sub(vs0[k], v0)
            if not positive(cross(v, vs[k]), cross(v0, vs0[k])):
                return False
            for j, u in enumerate(vs+ws):
                if j in (i, k):
                    continue
                t = cross(e, sub(u, v))
                if t.v.lo <= 0 and not positive(t, cross(e0, sub((vs0+ws0)[j], v0))):
                    return False
        return True
    except ValueError:
        return False


def cover(lo=4*UNIT, hi=9*UNIT//2, construct=geometry):
    todo = [(lo, hi, 0)]
    cells = []
    while todo:
        x, y, depth = todo.pop()
        if check(x, y, construct):
            cells.append((x, y, depth))
        else:
            require(depth < 15, "continuous cycle cover failed")
            m = (x+y)//2
            todo.extend(((m, y, depth+1), (x, m, depth+1)))
    require(cells[0][0] == lo and cells[-1][1] == hi and
            all(a[1] == b[0] for a, b in zip(cells, cells[1:])), "coverage gap")
    return cells


if __name__ == "__main__":
    cells = cover()
    print(len(cells), max(c[2] for c in cells))
