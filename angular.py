"""Exact outer bounds on rotation frequency via cylinder probabilities."""
from fractions import Fraction as F
from enclose import Box, UNIT, ONE
from periods import predicted
from post import check_integer, integer_maps, product, require


def support(vs, x, y, i):
    """Linear objective on a strictly convex CCW polygon. A local max is global."""
    n = len(vs)

    def score(j):
        a, b = vs[j % n]
        return x*a+y*b

    if score(i-1) > score(i):
        i = max(range(n), key=score)
    while score(i+1) > score(i):
        i = (i+1) % n
    require(score(i-1) <= score(i) >= score(i+1), "support maximum")
    return score(i), i


def norm_bound(vs, word, p, q, maps):
    """Outward operator norm with a shared scalar, after the one-step polygon check."""
    a, b, c, d = product(word, p, q)
    # The same positive multiplier applies to every entry, sign included.
    u, v = word.count("+"), word.count("-")
    scalar = F(maps[0][2], q*UNIT)**u * F(maps[1][2], q*UNIT)**v
    maximum, i = F(0), 0
    for (x, y), (X, Y) in zip(vs, vs[1:]+vs[:1]):
        l, m = Y-y, x-X
        rhs = l*x+m*y
        top, i = support(vs, l*a+m*c, l*b+m*d, i)
        maximum = max(maximum, F(top, rhs))
    return maximum*scalar


def exclusions(j):
    """One choice of lifts for each test cylinder. Return integers removed mod 1."""
    yield "-+-", [0, 1, 1]
    yield "+-++-", [0, 0, 1, 1, 1]
    for k in range(j+1):
        w = "+++"+"--++"*k+"+"
        yield w, [0]+[(i-1)//4 for i in range(1, len(w))]
    w = "-++"+"--++"*j+"-"
    yield w, [(i+3)//4 for i in range(len(w))]


def exclude(word, lifts, f_min, f_max, cap):
    """Open interval on which a single cylinder component is too long."""
    require(len(word) == len(lifts) and 0 < f_min <= f_max < 1 and cap >= 0,
            "bad cylinder data")
    lows = [t if s == "+" else t+f_max for t, s in zip(lifts, word)]
    highs = [t+f_min if s == "+" else t+1 for t, s in zip(lifts, word)]
    left, right = F(-1), F(1)
    # For every i,j require high_j - j*omega > low_i - i*omega + cap.
    for i, low in enumerate(lows):
        for j, high in enumerate(highs):
            diff = high-low-cap
            if j > i:
                right = min(right, diff/(j-i))
            elif i > j:
                left = max(left, diff/(j-i))
            elif diff <= 0:
                return None
    return (left, right) if left < right else None


def subtract(closed, op):
    if not op:
        return closed
    x, y = op
    out = []
    for a, b in closed:
        if x >= a:
            out.append((a, min(x, b)))
        if y <= b:
            out.append((max(y, a), b))
    return out


def enclose(case, j):
    p, q = case["p"], case["q"]
    vs = list(map(tuple, case["integer_vertices"]))
    mu, beta = Box(*case["alpha"]), Box(*case["relaxed_beta"])
    maps = integer_maps(p, q, mu, beta)
    check_integer(vs, maps)
    h = predicted(p, q)[0]
    rate = Box(*case["optimum"])
    slack = F((h*(beta-(ONE+mu)*rate)).hi, UNIT)
    require(slack >= 0, "negative slack")
    f_min, f_max = (F(UNIT+t, 2*UNIT) for t in (rate.lo, rate.hi))
    possible = [(F(0), F(1, 2))]
    tested = []
    for w, lifts in exclusions(j):
        gap = 1-norm_bound(vs, w, p, q, maps)
        # Round the loss down before dividing.
        floor = F((gap*UNIT)//1, UNIT)
        if floor <= 0:
            continue
        cap = len(w)*slack/floor
        cut = exclude(w, lifts, f_min, f_max, cap)
        possible = subtract(possible, cut)
        tested.append((w, int(floor*UNIT)))
    require(possible, "all rotations excluded")
    return possible, tested


if __name__ == "__main__":
    import json
    from pathlib import Path
    from transition import TIGHT
    data = json.loads((Path(__file__).parent/"results"/"transition.json").read_text())
    for c, (_, _, _, j, _) in zip((c for c in data["cases"] if not c["exact_pair"]), TIGHT):
        possible, tests = enclose(c, j)
        print(c["p"]/c["q"], [(float(x), float(y), float(y-x)) for x, y in possible], len(tests))
