"""Rotation codes, exact winding tests, and lower bounds for the intermediate regime."""
from fractions import Fraction as F
from math import gcd

from enclose import Box, ONE, TWO, UNIT, log_positive
from periods import predicted
from post import require, product, matrices, apply


def code(m, n, k):
    """Visit n circular slots in steps of m, with k consecutive positive slots."""
    if n < 1 or not 0 <= k <= n or not 0 <= m < n or gcd(m, n) != 1:
        raise ValueError("invalid reduced rotation or slot count")
    return "".join("+" if (i*m) % n < k else "-" for i in range(n))


def floor_turn(w, p, q):
    """Integer part of the lifted angular advance from e1, in half turns.

    The representative for a line lies at angle [0,pi). Each next map
    sends this interval into [theta_s, theta_s+pi), 0 < theta_s < pi/2.
    """
    if not w or set(w)-set("+-") or not p > q > 0:
        raise ValueError("bad signs or ratio")
    mats = matrices(p, q)
    x, y = 1, 0
    count = 0
    for s in w:
        x, y = apply(mats[s], (x, y))
        if y < 0 or (y == 0 and x < 0):
            x, y = -x, -y
            count += 1
    return count


def turns(w, p, q):
    """Lift displacement on an eigenline. Require two distinct real lines."""
    a, b, c, d = product(w, p, q)
    if (a+d)**2 <= 4*(a*d-b*c):
        return None
    j = floor_turn(w, p, q)
    # On an invariant line the integer displacement is j or j+1.
    # A negative eigenvalue means an odd displacement.
    return j + ((j % 2) != (a+d < 0))


def identify(w, p, q):
    """Validate a primitive, two-sign rotation code and recover its m,n,k."""
    n = len(w)
    m = turns(w, p, q)
    k = w.count("+")
    require(m is not None and 0 < 2*m < n and gcd(m, n) == 1 and 0 < k < n,
            "invalid eigenline turn for a primitive rotation code")
    require(code(m, n, k) in w+w, "order disagrees with rotation code")
    return m, n, k


def log_radius(tr, det):
    """Enclose log spectral radius of a hyperbolic product, scaled to determinant one."""
    require(tr*tr > 4*det > 0, "positive discriminant required")
    z = Box.ratio(tr*tr, det)
    return log_positive((z-TWO+(z*(z-TWO*TWO)).sqrt())/TWO)/TWO


def patterns(p, q, limit):
    """Generate admissible small rotation cycles, with downward rounded long rates."""
    h = predicted(p, q)[0]
    for n in range(3, limit+1):
        det = (2*p*q)**n
        for m in range(1, (n+1)//2):
            if gcd(m, n) != 1:
                continue
            for k in range((n+1)//2, n):
                w = code(m, n, k)
                if turns(w, p, q) != m:
                    continue
                a, _, _, d = product(w, p, q)
                y = log_radius(a+d, det)/(h*Box.ratio(n))
                yield m, n, k, F(2*k-n, n), F(y.lo, UNIT)


def best(p, q, limit):
    """A lower bound using only one cycle or adjacent counts at one winding.

    Returns (score, winding numerator, denominator, first plus count,
    second plus count, fraction of cells assigned to the first).
    """
    if limit < 4 or not p > q > 0:
        raise ValueError("require limit >=4 and p/q > 1")
    winner, prev = None, None
    for m, n, k, x, y in patterns(p, q, limit):
        candidate = min(x, y), m, n, k, k, F(1)
        if prev and prev[:3] == (m, n, k-1):
            X, Y = prev[3:]
            if X < Y and x > y:
                f = (x-y)/((x-y)+(Y-X))
                candidate = max(candidate, (f*X+(1-f)*x, m, n, k-1, k, f))
        if winner is None or candidate[0] > winner[0]:
            winner = candidate
        prev = m, n, k, x, y
    require(winner is not None, "no admissible short cycles")
    return winner


def factors(n):
    """All length-n factors of interval codings, with rotation between 0 and 1/2.

    Between consecutive Farey breakpoints the circular slot order is constant.
    At breakpoints, any positive-length phase cylinder persists on one side.
    """
    if n < 1:
        raise ValueError("positive length required")
    cuts = sorted({F(0), F(1, 2)} |
                  {F(i, j) for j in range(2, n) for i in range(1, j//2+1)})
    words = {"+"*n, "-"*n}
    for a, b in zip(cuts, cuts[1:]):
        m, q = a.numerator+b.numerator, a.denominator+b.denominator
        order = sorted(range(n), key=lambda j: m*j % q)
        for i in range(n):
            bits = ["-"]*n
            for j in range(n-1):
                bits[order[(i+j) % n]] = "+"
                words.add("".join(bits))
    return words
