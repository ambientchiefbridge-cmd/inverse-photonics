"""Certified finite enclosures for the two rotation parameters at an intermediate ratio."""
import argparse
from fractions import Fraction as F

from critical import require, isolate
from design import decimal, diagonal, material
from enclose import Box, UNIT, log_positive
from periods import predicted
from post import joined, product
from rotation import best, code, factors, floor_turn


def group_windows(p, q, n):
    """Keep the greatest squared Frobenius norm for each count and angle bin."""
    bins = {}
    for w in factors(n):
        key = w.count("+"), floor_turn(w, p, q), w.count("+-")
        a, b, c, d = product(w, p, q)
        score = (a*a+d*d)*p*q+b*b*q*q+c*c*p*p
        if key not in bins or score > bins[key]:
            bins[key] = score
    return bins


def support(p, q, n):
    """Find the support at the diagonal of the finite upper hull."""
    rows = []
    det = (2*p*q)**n
    h = predicted(p, q)[0]
    for (k, j, changes), score in sorted(group_windows(p, q, n).items()):
        sq = Box.ratio(score, p*q*det)
        y = log_positive(sq)/(Box.ratio(2*n)*h)
        rows.append((F(2*k-n, n), F(y.hi, UNIT), (F(j, n), F(changes, n-1))))
    upper = diagonal(rows)[0]
    weight = max([F(0)]+[(y-upper)/(y-x) for x, y, _ in rows if y > x])
    projected = [(weight*x+(1-weight)*y, j) for x, y, j in rows]
    require(0 <= weight <= 1 and max(z for z, _ in projected) <= upper, "bad finite dual")
    return upper, projected


def turn_range(rows, lower, n):
    """Linear optimization with one mean inequality. Extremes have support <= 2."""
    kept = [j for z, j in rows if z >= lower]
    for z, j in rows:
        if z >= lower:
            continue
        for Z, J in rows:
            if Z > lower:
                f = (lower-z)/(Z-z)
                kept.append(tuple(a+(b-a)*f for a, b in zip(j, J)))
    require(kept, "empty rotation projection")
    floors, changes = zip(*kept)
    return (max(F(0), min(floors)-F(1, n), min(changes)),
            min(F(1, 4), max(floors)+F(2, n), max(changes)))


def classify(p, q, n, limit):
    """Use inside the first and second thresholds. No assertion of finite termination."""
    _, u, den = isolate()
    if not (p > q > 0 and F(u, den)**2 < F(p, q) < 10 and
            (p <= 5*q or (p-5*q)**2 < 24*q*q) and n >= 2):
        raise ValueError("expected window >= 2 and ratio strictly inside the thresholds")
    lo, m, d, k, K, f = best(p, q, limit)
    hi, rows = support(p, q, n)
    left, right = turn_range(rows, lo, n)
    require(lo <= hi and left <= right, "inverted bounds")
    a, b = code(m, d, k), code(m, d, K)
    for i in range(d):
        u = a[i:]+a[:i]
        if joined(u, b, p, q):
            return (lo, hi), (left, right), (m, d, k, K), (material(u), material(b), f)
    raise ArithmeticError("unresolved junction")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("p", "q", "n"):
        parser.add_argument(arg, type=int)
    parser.add_argument("--period-limit", type=int, default=32)
    args = parser.parse_args()
    rate, angle, candidate, design = classify(args.p, args.q, args.n, args.period_limit)
    for name, (a, b) in [("Normalized rate", rate), ("Half turns per cell", angle)]:
        print(name, f"[{decimal(a)}, {decimal(b, True)}]")
    print("Lower-bound candidate (m, denominator, first count, second count)", candidate)
    print("Physical periods", *design[:2], "first cell share", decimal(design[2]))
