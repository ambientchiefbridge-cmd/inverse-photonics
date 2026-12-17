"""Replay the transition, replacement designs, upper bounds and failed simplifications."""
import band
import critical
from design import material, decimal, F
from enclose import Box, UNIT, ONE
from periods import periodic_rates
from post import (R, T, packet, envelope, joined, certify_exact, integer_maps,
                  rounded_hull, check_integer, require)

# p, q, i, j, scale in millionths. Pair W(i,j), W(i+1,j-1) or R,T.
EXACT = (
    (1987, 1000, 6, 2, 999242),
    (1997, 1000, 5, 2, 999172),
    (2198, 1000, 5, 1, 995566),
    (443, 200, 4, 1, 995130),
    (9, 4, 3, 1, 994250),
    (47, 20, 2, 1, 992490),
    (4, 1, None, None, 1200000),
    (9, 2, None, None, 1225000),
)

# p, q, i, j, concatenation steps. Start with W(i,j), W(i+1,j).
TIGHT = (
    (1817622661, 10**9, 68, 19, 0),
    (1817623, 10**6, 50, 14, 0),
    (181763, 10**5, 40, 11, 0),
    (909, 500, 29, 8, 0),
    (73, 40, 19, 5, 0),
    (37, 20, 12, 3, 1),
    (19, 10, 9, 2, 1),
    (2, 1, 5, 1, 3),
    (21, 10, 5, 1, 3),
    (5, 2, 2, 0, 4),
)


def ticks(t):
    return [t.lo, t.hi]


def refine(p, q, i, j, steps):
    left, right = packet(i, j), packet(i+1, j)
    history = []
    for k in range(steps+1):
        rate = envelope(p, q, left, right)[2]
        require(joined(left, right, p, q), "failed junction")
        if history:
            require(rate.lo > history[-1]["rate"][1], "no strict refinement")
        history.append(dict(lengths=[len(left), len(right)], rate=ticks(rate)))
        if k == steps:
            break
        w = left+right
        x, y, _ = periodic_rates(w, p, q)
        if x.hi < y.lo:
            left = w
        elif y.hi < x.lo:
            right = w
        else:
            raise ArithmeticError("ambiguous refinement")
    return (left, right), history


def record(p, q, words, scale=None):
    require(joined(*words, p, q), "junction unresolved")
    alpha, beta, rate, fraction, old = envelope(p, q, *words)
    data = dict(p=p, q=q, signs=words, physical_periods=list(map(material, words)),
                alpha=ticks(alpha), beta=ticks(beta), old=ticks(old), first_fraction=ticks(fraction))
    if scale is not None:
        n, margin = certify_exact(p, q, words, Box.ratio(scale, 10**6))
        data.update(scale_millionths=scale, vertices=n, margin_floor=margin, exact_pair=True)
        upper = rate
    else:
        relaxed = beta+Box.ratio(1, 10**17)
        maps = integer_maps(p, q, alpha, relaxed)
        vs, steps = rounded_hull(maps, 600)
        check_integer(vs, maps)
        upper = relaxed/(ONE+alpha)
        data.update(relaxed_beta=ticks(relaxed), vertices=len(vs), iterations=steps,
                    exact_pair=False, integer_vertices=vs)
    require(0 < (upper.hi-rate.lo)*10**17 < UNIT, "wide enclosure")
    data.update(optimum=[rate.lo, upper.hi])
    return data


def check():
    root = critical.check()
    cells = band.cover()
    cases = []
    for p, q, i, j, scale in EXACT:
        words = (R, T) if i is None else (packet(i, j), packet(i+1, j-1))
        cases.append(record(p, q, words, scale))
    for p, q, i, j, steps in TIGHT:
        words, history = refine(p, q, i, j, steps)
        data = record(p, q, words)
        data["refinement"] = history
        cases.append(data)
    # An attractive but incorrect shortcut. At 9/4, introducing a join
    # every cycle loses against separate macroscopic runs.
    case = next(t for t in cases if (t["p"], t["q"]) == (9, 4))
    a, b = case["signs"]
    _, _, grouped, _, _ = envelope(9, 4, a, b)
    _, _, mixed, _, _ = envelope(9, 4, a+b, b)
    require(mixed.hi < grouped.lo and joined(a+b, b, 9, 4), "missing mixing reversal")
    print(f"Transition root isolated. Verified {len(cells)} intervals at 4 to 4.5, "
          f"{len(EXACT)} exact pairs including endpoints, {len(TIGHT)} strict brackets.")
    return dict(transition=root, five_sign_cover_r=cells, cases=cases,
                mixing_at_9_over_4=dict(grouped=ticks(grouped), interleaved=ticks(mixed)))


def summary(data):
    for c in sorted(data["cases"], key=lambda x: F(x["p"], x["q"])):
        def show(tick, up=False):
            return decimal(F(tick, UNIT), up, 18)
        yield dict(p=c["p"], q=c["q"], exact_pair=c["exact_pair"],
                   lower=show(c["optimum"][0]), upper=show(c["optimum"][1], True),
                   old_upper=show(c["old"][1], True), vertices=c["vertices"],
                   first_cell_fraction_floor=show(c["first_fraction"][0]),
                   first_signs=c["signs"][0], second_signs=c["signs"][1],
                   first_material_period=c["physical_periods"][0],
                   second_material_period=c["physical_periods"][1])


if __name__ == "__main__":
    for c in summary(check()):
        print(c["p"], c["q"], c["lower"], c["upper"], c["first_cell_fraction_floor"])
