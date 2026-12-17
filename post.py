"""Certified post-transition designs. No decisions from approximate decimals."""
from enclose import ONE, TWO, UNIT, Box
from periods import periodic_rates, predicted
from polygon import P, Q, neg, sub, cross, norm2
from critical import require

R = "+++--"
T = "++++-"


def packet(i, j):
    """Q^i R P^j in the signed frame. R is Q followed by one minus."""
    if min(i, j) < 0:
        raise ValueError("negative run count")
    return Q*i + R + P*j


def envelope(p, q, left, right):
    require(all(w and 2*w.count("+") >= len(w) for w in (left, right)), "sign orientation")
    x, y, old = periodic_rates(left, p, q)
    X, Y, _ = periodic_rates(right, p, q)
    require(x.hi < y.lo and Y.hi < X.lo and x.hi < X.lo and Y.hi < y.lo and
            Y.lo > 0, "cycles must bracket the diagonal with negative slope")
    alpha = (y-Y)/(X-x)
    beta = y+alpha*x
    rate = beta/(ONE+alpha)
    fraction = (X-Y)/((X-Y)+(y-x))
    require(rate.lo > old.hi, "no strict improvement")
    return alpha, beta, rate, fraction, old


def exponential(z):
    """Enclose exp(z) for |z| <= 2 by summation on [0,1/8] and four squarings."""
    if z.lo < -2*UNIT or z.hi > 2*UNIT:
        raise ValueError("exponential argument out of range")

    def endpoint(t):
        x = Box.ratio(abs(t), 16*UNIT)
        term = result = ONE
        for i in range(1, 21):
            term = term*x/Box.ratio(i)
            result = result+term
        # The tail is bounded by the last included term (ratio <= 1/168).
        result = result+Box(0, term.hi)
        for _ in range(4):
            result = result*result
        return result if t >= 0 else ONE/result

    return Box(endpoint(z.lo).lo, endpoint(z.hi).hi)


def weights(h, alpha, beta):
    require(alpha.lo > 0, "nonpositive weight")
    return {"+": exponential((alpha-beta)*h), "-": exponential((-alpha-beta)*h)}


def orientation(a, b, c):
    return (b[0]-a[0])*(c[1]-a[1])-(c[0]-a[0])*(b[1]-a[1])


def hull(points):
    """Integer coordinates only. Remove collinear points on every edge."""
    pts = sorted(set(points))
    if len(pts) < 3:
        return pts

    def half(items):
        out = []
        for p in items:
            while len(out) >= 2 and orientation(out[-2], out[-1], p) <= 0:
                out.pop()
            out.append(p)
        return out[:-1]

    return half(pts)+half(reversed(pts))


def matrices(p, q):
    return {"+": (q, -p, q, p), "-": (p, -p, q, q)}


def apply(m, w):
    a, b, c, d = m
    x, y = w
    return a*x+b*y, c*x+d*y


def product(word, p, q):
    mats = matrices(p, q)
    v, w = (1, 0), (0, 1)
    for s in word:
        v, w = apply(mats[s], v), apply(mats[s], w)
    (a, c), (b, d) = v, w
    return a, b, c, d


def projector(word, p, q):
    """Dominant projector in integer coordinates, or None at zero exponent."""
    a, b, c, d = product(word, p, q)
    tr = a+d
    disc = tr*tr-4*(a*d-b*c)
    if disc <= 0:
        return None
    scale = abs(tr)
    s = 1 if tr > 0 else -1
    gap = Box.ratio(disc, scale**2).sqrt()
    k = Box.ratio(s*(a-d), scale)/gap
    return (ONE+k)/TWO, Box.ratio(s*b, scale)/gap, Box.ratio(s*c, scale)/gap, (ONE-k)/TWO


def joined(left, right, p, q):
    """Check that the product of leading projectors cannot vanish."""
    x, y = projector(left, p, q), projector(right, p, q)
    if x is None or y is None:
        return True   # inverse of a zero-exponent period grows subexponentially
    for v in ((x[0], x[2]), (x[1], x[3])):
        if any(t.lo > 0 or t.hi < 0 for t in apply(y, v)):
            return True
    return False


def eigenvector(word, p, q):
    """Unit leading vector of the original U product, from integer matrices."""
    a, b, c, d = product(word, p, q)
    trace = a+d
    disc = trace*trace-4*(a*d-b*c)
    require(disc > 0 and b != 0, "hyperbolic product and eigenvector required")
    size = abs(trace)
    root = Box.ratio(disc, size**2).sqrt()
    lam = (ONE+root)/TWO
    if trace < 0:
        lam = -lam
    # Undo the diagonal conjugation used by the integer representatives.
    u = Box.ratio(b, size), (lam-Box.ratio(a, size))*Box.ratio(p, q).sqrt()
    length = norm2(u).sqrt()
    return tuple(t/length for t in u)


def cycles(p, q, words, alpha, beta, scale):
    h = predicted(p, q)[0]
    a = Box.ratio(p, q).sqrt()
    b = ONE/a
    weights0 = weights(h, alpha, beta)

    def step(s, v):
        x, y = v
        c, d = (b, a) if s == "+" else (a, b)
        t = weights0[s]/TWO.sqrt()
        return (c*x-y)*t, (x+d*y)*t

    vertices, other = [], []
    for word, ratio in zip(words, (ONE, scale), strict=True):
        v = tuple(t*ratio for t in eigenvector(word, p, q))
        for s in word:
            vertices.append(v)
            other.append(step("-" if s == "+" else "+", v))
            v = step(s, v)
    return vertices+list(map(neg, vertices)), other+list(map(neg, other))


def certify_exact(p, q, words, scale):
    """Every prescribed image closes algebraically. Prove strict alternate images."""
    alpha, beta, rate, fraction, old = envelope(p, q, *words)
    vs, ws = cycles(p, q, words, alpha, beta, scale)
    # The hull of the centers only proposes a permutation. Verify all signs below.
    def center(v):
        return tuple(t.lo+t.hi for t in v)
    indices = {center(v): i for i, v in enumerate(vs)}
    order = [indices[t] for t in hull(indices)]
    n = len(vs)
    require(n == len(order), "missing extremal point")
    margins = []
    for j, i in enumerate(order):
        k = order[(j+1) % n]
        a, b = vs[i], vs[k]
        edge = sub(b, a)
        margins.append(cross(a, b).lo)
        margins.extend(cross(edge, sub(v, a)).lo for m, v in enumerate(vs) if m not in (i, k))
        margins.extend(cross(edge, sub(w, a)).lo for w in ws)
    require(min(margins) > 0, "failed invariant polygon")
    return n, min(margins)


def integer_maps(p, q, alpha, beta):
    """Each exact image of a vertex lies on the radius to this outer image."""
    scale = Box.ratio(2*p*q).sqrt()
    factors = weights(predicted(p, q)[0], alpha, beta)
    return tuple(tuple(x*(factors[s]/scale).hi for x in m)
                 for s, m in matrices(p, q).items())


def rounded_hull(maps, max_steps=1500):
    """Propose a polygon using a slightly inflated pair and rounded vertices."""
    u = UNIT
    vs = [(u, 0), (0, u), (-u, 0), (0, -u)]
    for step in range(max_steps):
        pts = vs.copy()
        for m in maps:
            for v in vs:
                x, y = apply(m, v)
                w = (x*(u+1024)+u*u//2)//(u*u), (y*(u+1024)+u*u//2)//(u*u)
                pts.extend((w, neg(w)))
        updated = hull(pts)
        if updated == vs:
            return vs, step
        vs = updated
    raise ArithmeticError(f"no polygon after {max_steps} steps, {len(vs)} vertices")


def check_integer(vs, maps):
    """Independent inclusion check by integer half-plane tests, no iteration error."""
    require(len(vs) >= 4 and vs == hull(vs), "bad convex hull")
    images = [apply(m, v) for v in vs for m in maps]
    for a, b in zip(vs, vs[1:]+vs[:1]):
        x, y = a[1]-b[1], b[0]-a[0]
        rhs = (x*a[0]+y*a[1])*UNIT
        require(rhs < 0, "origin outside polygon")
        require(all(x*u+y*v > rhs for u, v in images), "image outside polygon")
