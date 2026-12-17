"""Standalone proof calculations for H/L = 2. No project imports or saved inputs.

Run with python -I -S audit_two.py in an empty directory containing just this file.
All proof decisions are integer or rational comparisons. See AUDIT_TWO.md.
"""
from fractions import Fraction as F
from math import isqrt
import json

PLUS = (1, -2, 1, 2)
MINUS = (2, -2, 1, 1)
IDENTITY = (1, 0, 0, 1)
Q = "+++-"
TAIL = "-++--"
A, B = Q*6+TAIL, Q*7+TAIL
# A trial upper certificate. These guesses are only used after verifying containment.
S = 10**48
U0 = 4650322428091312045395908415361865 * 10**14
V0 = 3786778627770967925817618091994799 * 10**14
# Coarse outward brackets for the unknown supporting scalars, checked below.
UL, UH = (46503224280 * 10**37, 46503224282 * 10**37)
VL, VH = (37867786277 * 10**37, 37867786279 * 10**37)
DEPTH = 28
ANCHOR = A+B
PATTERNS = ("-+-", "---", "++++", "+-++-", "-++-+", "--+++--", "+++--+++", "-++--++-",
            *("--"+Q*i+"+++--" for i in range(1, 5)), "+-"+Q*6+"+")
MIXED = ("+++--++-", "-++--+++")
EPS = F(1, 10**19)  # only the original rounded control uses this tolerance


def check(test, msg):
    if not test:
        raise ArithmeticError(msg)


def times(m, n):
    a, b, c, d = m
    x, y, z, w = n
    return a*x+b*z, a*y+b*w, c*x+d*z, c*y+d*w


def prod(word):
    check(not set(word)-set("+-"), "unknown sign")
    m = IDENTITY
    for s in word:
        m = times(PLUS if s == "+" else MINUS, m)
    a, b, c, d = m
    check(a*d-b*c == 4**len(word), "bad determinant")
    return m


def log2(x):
    """Enclose log2 of a positive Fraction by extracting 160 binary digits."""
    check(isinstance(x, F) and x > 0, "positive rational required")
    p, q = x.numerator, x.denominator
    e = p.bit_length()-q.bit_length()
    p <<= max(-e, 0)
    q <<= max(e, 0)
    if p < q:
        e -= 1
        p *= 2
    check(q <= p < 2*q, "bad normalization")
    base = 1 << 512
    lo, hi = p*base//q, -(-p*base//q)
    prefix = e
    for _ in range(160):
        lo, hi = lo*lo//base, -(-hi*hi//base)
        prefix *= 2
        if lo >= 2*base:
            prefix += 1
            lo, hi = lo//2, (hi+1)//2
        else:
            check(hi < 2*base, "ambiguous binary logarithm digit")
    return F(prefix, 1 << 160), F(prefix+1, 1 << 160)


def spectral_lower(w):
    a, _, _, d = prod(w)
    n = len(w)
    tr = abs(a+d)
    disc = tr*tr-4*4**n
    check(disc > 0, "nonhyperbolic test cycle")
    rho_lo = F(tr+isqrt(disc), 2 << n)
    return F(2*w.count("+")-n, n), 2*log2(rho_lo)[0]/n


def polygon(points):
    # Monotone chain in counterclockwise orientation.
    def arc(ordered):
        line = []
        for x, y in ordered:
            while len(line) >= 2:
                a, b = line[-2]
                c, d = line[-1]
                if (c-a)*(y-b) > (d-b)*(x-a):
                    break
                line.pop()
            line.append((x, y))
        return line[:-1]
    pts = sorted(set(points))
    return arc(pts)+arc(reversed(pts))


def edges(vertices):
    """Polar vertices (i,j)/r for raw integer polygon, with full facet checks."""
    check(len(vertices) >= 4 and len(set(vertices)) == len(vertices), "degenerate")
    check(set(vertices) == {(-a, -b) for a, b in vertices}, "lost symmetry")
    for (x, y), (z, w) in zip(vertices, vertices[1:]+vertices[:1]):
        i, j, r = w-y, x-z, x*w-y*z
        check(r > 0, "origin outside")
        for a, b in vertices:
            if (a, b) not in ((x, y), (z, w)):
                check(a*i+b*j < r, "invalid or non-strict edge")
        yield i, j, r


def maps(u, v):
    return [tuple(c*z for z in m) for c, m in [(u, PLUS), (v, MINUS)]]


def construct(seed, matrices, limit):
    # Odd rounding towards zero commutes with central symmetry.
    def trunc(x):
        return x//S if x >= 0 else -((-x)//S)
    vertices = [seed, (-seed[0], -seed[1])]
    for _ in range(limit):
        images = [(trunc(a*x+b*y), trunc(c*x+d*y)) for a, b, c, d in matrices
                  for x, y in vertices]
        new = polygon(vertices+images)
        if new == vertices:
            return new
        vertices = new
    return vertices


def invariant(vertices, u, v):
    """Return exact minimum relative slack, by generator, over every facet."""
    facets = list(edges(vertices))
    slacks = []
    for a, b, c, d in maps(u, v):
        images = [(a*x+b*y, c*x+d*y) for x, y in vertices]
        worst = max(F(max(i*x+j*y for x, y in images), S*r) for i, j, r in facets)
        check(worst < 1, "upper certificate fails")
        slacks.append(1-worst)
    return slacks


def rates(witness=None):
    # Slightly larger scalars to propose the polygon only.
    vertices = construct((S, 0), maps(U0+1000, V0+1000), 400)
    slack = invariant(vertices, U0, V0)
    if witness is not None:
        witness.update(scale=S, proposals=[U0,V0], rectangle=[[UL,UH],[VL,VH]],
                       polygon=vertices, relative_slack=list(map(str, slack)))
    p, P = log2(F(2*U0, S))
    q, R = log2(F(2*V0, S))
    check(p > R and P < 0, "wrong separating slope")
    t_hi = -(p+q)/(1+p-R)
    small, big = A+B+B, A+B+B+B
    x, y = spectral_lower(small+small+big)
    X, Y = spectral_lower(small+big)
    check(x < y and Y < X and x < X and y > Y, "lower bracket fails")
    share = (X-Y)/(X-Y+y-x)
    t_lo = share*x+(1-share)*X
    check(x < t_lo <= t_hi < X and 0 < t_lo < t_hi < 1, "bad optimum interval")
    m = (y-t_hi)/(t_hi-x)
    M = (t_hi-Y)/(X-t_hi)
    check(0 < m <= M < 1, "bad supporting slope interval")
    # Invert logs exactly by testing proposed rational endpoints.
    for a, b, lo, hi in [(UL, UH, m*(1-t_hi)-t_hi, M*(1-t_lo)-t_lo),
                          (VL, VH, -M*(1+t_hi)-t_hi, -m*(1+t_lo)-t_lo)]:
        check(2*log2(F(2*a, S))[1] < lo <= hi < 2*log2(F(2*b, S))[0],
              "scalar bounds fail")
    return t_lo, t_hi, m, M, len(vertices)


def exact_hull(seed, depth, transpose=False):
    """At level j every point is represented with denominator base**j."""
    base = 10**11
    check(S % base == 0 and UL % (S//base) == VL % (S//base) == 0, "scalar grid")
    generators = maps(UL//(S//base), VL//(S//base))
    if transpose:
        generators = [(a,c,b,d) for a,b,c,d in generators]
    vertices = [seed, (-seed[0], -seed[1])]
    for _ in range(depth):
        keep = [(base*x,base*y) for x,y in vertices]
        images = [(a*x+b*y,c*x+d*y) for x,y in vertices for a,b,c,d in generators]
        vertices = polygon(keep+images)
    return vertices, base**depth


def exclusion_bounds(anchor, depth, witness=None):
    """Exact primal/dual bounds. No rounding, guessed error tolerance or float."""
    check(anchor and depth > 0 and 2*S < 5*UL and 0 < VL <= VH and 0 < UL <= UH,
          "invalid anchor or supporting rectangle")
    a,b,c,d = prod(anchor)
    check(a != 0, "zero anchor pivot")
    g = F(UL,S)**anchor.count("+") * F(VL,S)**anchor.count("-")
    # N((a,c))=1.  Subtracting (a,c)^T (g/a) (a,b) from g F leaves
    # only the bottom-right entry g*det(F)/a. Its N-operator norm is <= eta.
    residual = g*4**len(anchor)/a
    check(g*d-g*b*c/a == residual, "anchor identity")
    eta = 16*abs(residual)
    primal, den = exact_hull((a,c),depth)
    dual, dual_den = exact_hull((a,b),depth,transpose=True)
    left, right = list(edges(primal)), list(edges(dual))
    # The raw primal and dual points represent K after division by den
    # and L after multiplication by |g/a| / dual_den (central symmetry).
    common = (1+eta)*den*dual_den*abs(a)/g
    ratios = {}
    for w in (*PATTERNS, *MIXED):
        i,j,k,l = prod(w)
        # Polar vertices (x,y)/z of the integer dual, paired with every
        # supporting functional (r,s)/t of the integer primal.
        best = F(0)
        for x,y,z in right:
            X,Y = i*x+j*y,k*x+l*y
            for r,s,t in left:
                top = r*X+s*Y
                if top*best.denominator > best.numerator*t*z:
                    best = F(top,t*z)
        factor = F(UH,S)**w.count("+") * F(VH,S)**w.count("-")
        ratios[w] = best * common * factor
    if witness is not None:
        witness.update(anchor=anchor, depth=depth, eta=str(eta),
                       primal=primal, primal_scale=str(F(1,den)),
                       dual=dual, dual_scale=str(abs(g/a)/dual_den),
                       ratios={w:str(t) for w,t in ratios.items()})
    return ratios


def avoiding(patterns):
    """Only delete words containing one of the explicitly proved obstructions."""
    live, counts = [""], []
    for _ in range(27):
        live = [w+s for w in live for s in "+-" if not any(p in w+s for p in patterns)]
        counts.append(len(live))
    return sorted(live), counts


def certify_exclusions(witness):
    bounds = exclusion_bounds(ANCHOR, DEPTH, witness)
    check(ANCHOR == A+B and (ANCHOR.count("+"),ANCHOR.count("-")) == (43,19)
          and F(witness["eta"]) < F(13,10**7), "anchor size or error")
    check(len(set(PATTERNS)) == 13 and len(ANCHOR) == 62 and DEPTH == 28,
          "unexpected exclusion inputs")
    check([len(witness[k]) for k in ("primal","dual")] == [66,80], "wrong hull sizes")
    check(max(bounds[w] for w in PATTERNS) < F(999819,10**6), "unproved exclusion")
    check(all(bounds[w] >= 1 for w in MIXED), "mixed endpoint control changed")
    live, counts = avoiding(PATTERNS)
    check(len(live) == 34 and len({w[:-1] for w in live}) == 33, "wrong graph size")
    return live, counts


# Retained 1.0 calculation for regression comparisons. Not used by audit().
def rounded_anchor(w, depth=60):
    a, b, c, d = prod(w)
    weight = F(UL, S)**w.count("+") * F(VL, S)**w.count("-")
    z = S, c*S//a
    ell = (weight*a*S)//1, (weight*b*S)//1
    check(abs(z[1]) < S and UL*5 > 2*S, "anchor out of range")
    delta = max(abs(weight*e-F(i*j, S*S)) for e, (i, j) in zip(
        (a, b, c, d), [(x, y) for x in z for y in ell]))
    # Eccentricity <= 16. N and N* of any coordinate rounding error <= 64/S.
    return z, ell, 32*delta+F(depth*64, S)


def sandwiched():
    depth = 60
    z, ell, charge = rounded_anchor(A+B+B+A+B+B+B,depth)
    check(charge < EPS, "insufficient anchor accuracy")
    ms = maps(UL, VL)
    primal = construct(z, ms, depth)
    dual = construct(ell, [(a, c, b, d) for a, b, c, d in ms], depth)
    return list(edges(primal)), list(edges(dual))


def forbidden(word, mat, primal, dual):
    # Check (1+eps)^2 g M D^polar strictly inside C. Every edge, every vertex.
    a, b, c, d = mat
    factor = (1+EPS)**2 * F(UH, S)**word.count("+") * F(VH, S)**word.count("-")
    num, den = factor.numerator*S*S, factor.denominator
    for x, y, z in dual:
        u, v = (a*x+b*y)*num, (c*x+d*y)*num
        scale = den*z
        if any(i*u+j*v >= r*scale for i, j, r in primal):
            return False
    return True


def windows(primal, dual):
    live = {"": IDENTITY}
    removed, counts = [], []
    for n in range(1, 28):
        nxt = {}
        for w, m in sorted(live.items()):
            for s, step in [("+", PLUS), ("-", MINUS)]:
                y = w+s
                if y[1:] in live:
                    v = times(step, m)
                    if forbidden(y, v, primal, dual):
                        removed.append(y)
                    else:
                        nxt[y] = v
        live = nxt
        counts.append(len(live))
    return sorted(live), removed, counts


def graph(words):
    """Every path is a concatenation of the two first returns at the unique fork."""
    out = {}
    for w in words:
        check(len(w) == 27, "wrong window size")
        out.setdefault(w[:-1], []).append(w[-1])
    check(set(out) == {w[1:] for w in words}, "dangling edge")
    branches = [v for v in out if len(out[v]) != 1]
    check(len(branches) == 1, "nonunique fork")
    root, = branches
    for v in out:
        for _ in range(len(out)):
            if v == root:
                break
            v = v[1:]+out[v][0]
        check(v == root, "cycle avoiding fork")
    returns = []
    for s in out[root]:
        v = root[1:]+s
        while v != root:
            s += out[v][0]
            v = v[1:]+s[-1]
        returns.append(s)
    check(sorted(returns, key=len) == [TAIL+Q*6, Q+TAIL+Q*6], "unexpected returns")
    return root


def blocks():
    """Projective separation and the common basis for the 2-adic obstruction."""
    right = (F(5364, 10000), F(5366, 10000))
    left = (F(1119, 1000), F(1122, 1000))
    image_r, image_l, reduced = [], [], []
    for word, power in [(A, 16), (B, 18)]:
        m = prod(word)
        a, b, c, d = map(abs, m)
        check(min(a, b, c, d) > 0 and (min(m) > 0 or max(m) < 0), "mixed signs")
        image_r.append([(c+d*r)/(a+b*r) for r in right])
        image_l.append([(b+d*l)/(a+c*l) for l in left])
        # C = ((2,0),(1,2)), C^-1 = adj(C)/4
        z = times((2, 0, -1, 2), times(m, (2, 0, 1, 2)))
        check(all(i % (4 << power) == 0 for i in z), "nonintegral conjugate")
        normed = [i//(4 << power) for i in z]
        check([i % 2 for i in normed] == [0, 1, 0, 1], "parity obstruction fails")
        reduced.append(normed)
        check(power < F(len(word), 2)+word.count("-"), "trace valuation gap")
    check(right[0] < image_r[1][0] < image_r[1][1] < image_r[0][0]
          < image_r[0][1] < right[1], "right separation fails")
    check(left[0] < image_l[0][0] < image_l[0][1] < image_l[1][0]
          < image_l[1][1] < left[1], "left separation fails")
    return reduced


def lift(lo, hi):
    """Verify circle spelling on two rectangles with affine boundaries in p."""
    for w in (A, B):
        for p in (lo, hi):
            width = 29+4*p
            step, cut = 7+p, 20+3*p
            a, b = (0, 1-p) if w == A else (1-p, 1)
            check(0 <= a < b <= 1 and 7*step-width == cut, "invalid cut")
            shift = len(w)*step-(7 if w == A else 8)*width
            check(shift == (p if w == A else p-1), "invalid block return")
        for i, s in enumerate(w, 2):
            k = (20+3*lo+i*(7+lo)+(0 if w == A else 1-lo))//(29+4*lo)
            for p in (lo, hi):
                width = 29+4*p
                step, cut = 7+p, 20+3*p
                a, b = (0, 1-p) if w == A else (1-p, 1)
                x = cut+i*step-k*width
                lower, upper = (0, cut) if s == "+" else (cut, width)
                check(lower <= x+a < x+b <= upper, "circle spelling fails")


def decimal(x, up=False, places=36):
    factor = 10**places
    i = -((-x*factor)//1) if up else (x*factor)//1
    return f"{i//factor}.{i%factor:0{places}d}"


def interval(lo, hi):
    return [decimal(lo), decimal(hi, True)]


def audit():
    upper, lower = {}, {}
    t, T, mu, MU, size = rates(upper)
    check(size == 650 and F(38,100) < t < T < F(40,100)
          and F(29635,100000) < mu <= MU < F(29637,100000), "printed rate or slope bounds")
    check(T-t < F(3, 10**34), "wide rate enclosure")
    live, counts = certify_exclusions(lower)
    root = graph(live)
    reduced = blocks()
    p, P = [(29*z-11)/(2-4*z) for z in (t, T)]
    check(F(7, 10) < p < P < F(71, 100), "block fraction")
    lift(p, P)
    return dict(rate=interval(t, T), slope=interval(mu, MU),
                fraction_B_by_blocks=interval(p, P), turn=interval((3+t)/14, (3+T)/14),
                vertices=[size, len(lower["primal"]), len(lower["dual"])], excluded=list(PATTERNS),
                upper_witness=upper, exclusion_witness=lower,
                surviving_counts=counts, windows=live, fork=root, blocks=[A, B],
                conjugates=reduced)


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
