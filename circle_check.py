"""Reproduce slope, plateau, angular exclusion and denominator certificates."""
from fractions import Fraction as F

import alignment
from angular import enclose
from design import decimal
from plateaus import BANDS, certify
from post import require
from rotation import identify
from slope import prove, barrier
from parity import identities
from transition import TIGHT


def farey(lo, hi):
    """Find the least possible denominator, then certify by adjacent parents."""
    require(0 < lo <= hi < 1, "need a closed interior interval")
    mid = (lo+hi)/2
    low, high = 1, mid.denominator
    while low+1 < high:
        n = (low+high)//2
        if lo <= mid.limit_denominator(n) <= hi:
            high = n
        else:
            low = n
    w = mid.limit_denominator(high)
    m, n = w.numerator, w.denominator
    b = pow(m, -1, n)
    a = (b*m-1)//n
    c, d = m-a, n-b
    require(b*c-a*d == 1 and F(a, b) < lo <= w <= hi < F(c, d), "Farey certificate")
    return F(a, b), w, F(c, d)


def check(data):
    identities()
    gap = barrier()
    slope_cover = prove()
    extra = [(s, certify(s)) for s in BANDS]
    turn_rows = []
    proof = {}
    runs = {(p, q): j for p, q, _, j, _ in TIGHT}
    for case in data["cases"]:
        p, q = case["p"], case["q"]
        ratio = F(p, q)
        A, B = [identify(w, p, q) for w in case["signs"]]
        info = dict(first=A, second=B)
        if case["exact_pair"]:
            m, n, k = A
            require(B == (m, n, k+1), "unexpected exact pair")
            lo = hi = F(m, n)
        else:
            require(A[0]*B[1] != B[0]*A[1], "different windings control missing")
            bounds, tests = enclose(case, runs[p, q])
            require(len(bounds) == 1, "disconnected turn enclosure")
            lo, hi = bounds[0]
            info.update(cylinder_loss_ticks=tests)
        parents = farey(lo, hi)
        info.update(turn_interval=[str(lo), str(hi)], farey=list(map(str, parents)))
        proof[str(ratio)] = info
        d, j, prefix = "", "", ""
        if not case["exact_pair"]:
            j = runs[p, q]
            cert = alignment.check(case, lo, hi, j)
            lo, hi = map(F, cert["aligned_turn"])
            narrow = farey(lo, hi)
            prefix = narrow[1].denominator
            d = cert["distance"]
            require(prefix > d, "prefix too short to compare floors")
            cert.update(farey=list(map(str, narrow)), prefix=prefix)
            info["alignment"] = cert
        turn_rows.append((ratio, ratio, lo, hi, d, j, prefix))
    for (start, end, m, n, k, _, _), cells in extra:
        turn_rows.append((F(start, 10), F(end, 10), F(m, n), F(m, n), "", "", ""))
    intervals = {F(key): tuple(map(F, obj["turn_interval"])) for key, obj in proof.items()}
    require(intervals[F(1997, 1000)][0] > intervals[F(21, 10)][1] and
            intervals[F(21, 10)][0] > intervals[F(2)][1] and
            intervals[F(2)][0] > intervals[F(2198, 1000)][1], "turn reversal missing")
    print(f"Circle proof: {len(slope_cover)} slope cells, {len(extra)} further certificates,"
          f" {len(runs)} irrational turns by strict local comparison.")
    return dict(slope=slope_cover, barrier_gap_ticks=gap, extra=extra, rotations=proof), [
        dict(start=str(start), end=str(end), turn_type="rational" if l == u else "irrational",
             exact_turn=str(l) if l == u else f"(f+{j})/{d}",
             turn_lower=decimal(l, False, 21), turn_upper=decimal(u, True, 21),
             distance=d, wraps=j, certified_prefix_cells=prefix)
        for start, end, l, u, d, j, prefix in sorted(turn_rows)]


if __name__ == "__main__":
    import json
    from pathlib import Path
    old = json.loads((Path(__file__).parent/"results"/"transition.json").read_text())
    _, rows = check(old)
    for row in rows:
        print(*row.values())
