"""Review entry point for the two proofs. Only Python 3.11+ standard library.

python -B review.py                 recompute both proofs and finite illustration
python -B review.py --proof I       recompute only the circle proof
python -B review.py --proof II      recompute only the block proof
python -B review.py --compare       also check the paper and frozen output
"""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path


def check(ok, why):
    if not ok:
        raise ArithmeticError(why)


def first():
    from transition import record, refine
    from enclose import UNIT
    from design import decimal
    import alignment
    import angular
    from post import integer_maps, product
    from optics import product as multiply
    from enclose import Box
    A, B = ("+++-"*n+"-++--" for n in (6, 7))
    pair, history = refine(2, 1, 5, 1, 3)
    check(pair == (A+B*2, A+B*3), "wrong periodic points")
    case = record(2, 1, pair)
    check(len(case["integer_vertices"]) == 266, "trial polygon size")
    vs = [tuple(v) for v in case["integer_vertices"]]
    check(set(vs) == {(-x, -y) for x, y in vs}, "trial polygon symmetry")
    aa, bb = Box(*case["alpha"]), Box(*case["relaxed_beta"])
    maps = integer_maps(2, 1, aa, bb)
    possible, losses = angular.enclose(case, 1)
    check(len(possible) == 1 and len(losses) == 5, "turn localization")
    # Cross-check every support evaluation with a full vertex-by-edge scan.
    for w, ticks in losses:
        a, b, c, d = product(w, 2, 1)
        images = [(a*x+b*y, c*x+d*y) for x, y in vs]
        top = max(F(max((v-y)*i+(x-u)*j for i, j in images), x*v-y*u)
                  for (x, y), (u, v) in zip(vs, vs[1:]+vs[:1]))
        upper = top*F(maps[0][2], UNIT)**w.count("+")*F(maps[1][2], UNIT)**w.count("-")
        check(((1-upper)*UNIT)//1 == ticks > 0, "support check")
    lo, hi = possible[0]
    data = alignment.check(case, lo, hi, 1)
    turn_lo, turn_hi = map(F, data["aligned_turn"])
    check(F(24, 100) < lo <= turn_lo <= turn_hi <= hi < F(243, 1000), "turn range")
    check(data["distance"] == 7 and data["wraps"] == 1 and
          data["radius"] == 260 and len(data["context"]) == 528, "bad cut geometry")
    t, T = (F(z, UNIT) for z in case["optimum"])
    m, M = (F(z, UNIT) for z in data["slope_ticks"])
    check(F(38, 100) < t <= T < F(40, 100) and 0 < m <= M < F(3, 10), "support range")
    check(7*turn_lo == (3+t)/2 and 7*turn_hi == (3+T)/2, "seven-step relation")
    # W = ((0,2),(2,-1)). Its inverse is ((1,2),(2,0))/4.
    reduced = {}
    for i in (2, 3):
        for j in (1, 2):
            w = "+"*i+"-"*j
            z = multiply((1, 2, 2, 0), multiply(product(w, 2, 1), (0, 2, 2, -1)))
            den = 4*2**(1+j)
            check(all(v % den == 0 for v in z), "nonintegral reduced run")
            mat = [v//den for v in z]
            check([v % 2 for v in mat] == ([1, 1, 0, 0] if j == 1 else [0, 0, 1, 1]),
                  "modular trace reduction")
            reduced[w] = mat

    def bounds(x, y):
        return [decimal(x, False, 21), decimal(y, True, 21)]
    return dict(rate=bounds(t, T), slope=bounds(m, M),
                turn_preliminary=bounds(lo, hi), turn=bounds(turn_lo, turn_hi),
                losses={w: decimal(F(v, UNIT), False, 18) for w, v in losses},
                replacement_gaps=[decimal(F(v, UNIT), False, 18)
                                  for v in data["improvement_ticks"]],
                reduced_runs=reduced, trial_vertices=vs, alignment=data,
                input_cycles=pair, history=history, precision_unit=UNIT,
                alpha=case["alpha"], relaxed_beta=case["relaxed_beta"])


def finite(turn):
    from optics import Media, exhaustive, response, fresnel
    from periods import physical
    words = set()
    for step in map(F, turn):
        signs = "".join("+" if (i*step)//1-((i-7)*step)//1 == 2 else "-" for i in range(32))
        words.add(physical(signs))
    check(len(words) == 1, "inconsistent prefix endpoints")
    prefix = words.pop()
    # The floors must be constant between the two rational endpoints.
    lo, hi = map(F, turn)
    check(all((i*lo)//1 == (i*hi)//1 for i in range(-7, 32)), "prefix ambiguity")
    result = {"phase_zero": prefix}
    for sub in (F(1), F(3, 2)):
        medium = Media(1, 2, 1, sub)

        def exact(w):
            pair = [fresnel(w, medium, j) for j in (False, True)]
            check(pair == [response(w, medium, j) for j in (False, True)], "Fresnel mismatch")
            return min(z[0] for z in pair)

        rows, total = [], 0
        for n, best, tied, count in exhaustive(16, medium):
            total += count
            check(tied and all(exact(w) == best for w in tied), "tie mismatch")
            score = exact(prefix[:n])
            check(score <= best, "finite comparison")
            rows.append(dict(n=n, count=count, ties=tied, optimum=str(best), prefix=str(score)))
        check(total == 131070, "enumeration size")
        result[str(sub)] = rows
    return result


def compute(which):
    if which == "I":
        return {"I": first()}
    import audit_two
    if which == "II":
        return {"II": audit_two.audit()}
    one, two = first(), audit_two.audit()
    for field in ("rate", "slope", "turn"):
        a, b = map(F, one[field])
        c, d = map(F, two[field])
        check(a <= c <= d <= b, "disjoint certificates: "+field)
    result = {"I": one, "II": two}
    if which != "proofs":
        result["finite"] = finite(one["turn"])
    return result


def compare(data):
    from paper_checks import check_paper
    check_paper(data)
    reference = json.loads((Path(__file__).parent/"results"/"review.json").read_text("utf8"))
    check(json.loads(json.dumps(data)) == {k: reference[k] for k in data}, "changed result")



if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proof", choices=["I", "II", "both"], default="both")
    parser.add_argument("--compare", action="store_true")
    args = parser.parse_args()
    data = compute(args.proof)
    if args.compare:
        compare(data)
        for k in ("I", "II"):
            if k in data:
                print("Proof", k, "rate", *data[k]["rate"])
        print("Paper displays, release files and selected reference sections verified.")
    else:
        print(json.dumps(data, indent=2))
