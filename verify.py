"""Offline proof checks and exact benchmark. Default mode compares a fresh replay."""
import argparse
import csv
import io
import json
from pathlib import Path

import review
import identities
import transition
import circle_check
import singles
from enclose import UNIT
from optics import ASYMMETRIC, MATCHED, Media, F, exhaustive, fresnel, response, score
from periods import counterexamples, physical, predicted
from polygon import P, Q, R_LIMIT, SCALE, prove

ROOT = Path(__file__).resolve().parent
A, B = physical(Q)[::-1], physical(P)     # HHLH, HLLH, substrate first
LIMIT = 20


def require(ok, why):
    if not ok:
        raise ArithmeticError(why)


def bounds(x):
    return [x.lo, x.hi]


def theorem():
    identities.check()
    cells = prove()
    print(f"Verified both exact identities and {len(cells)} intervals of a.")
    cases = []
    for p,q,w,x,y,t in counterexamples():
        doubled = physical(w+w)
        require(doubled[len(w):] == doubled[:len(w)].translate(str.maketrans("HL","LH")),
                "toggle frame conversion")
        cases.append(dict(p=p, q=q, signed=w, physical=doubled,
                          short=bounds(x), long=bounds(y), conjectured=bounds(t)))
        print(f"Counterexample at {p}/{q}: both rates > {t.approx():.10f}.")
    h,g,t = predicted(25,16)
    return dict(ticks_per_unit=UNIT, ratio_limit=R_LIMIT, scale=SCALE, a_cover=cells,
                counterexamples=cases, benchmark=dict(h=bounds(h),g=bounds(g),rate_over_h=bounds(t)))


def exact_response(word, media):
    values = []
    for long in (False,True):
        m = response(word,media,long)
        require(m == fresnel(word,media,long), "matrix/Fresnel disagreement")
        require(sum(m)==1 and min(m)>=0, "power check")
        values.append(m[0])
    return values


def rounded_design(blocks):
    # Benchmark materials only. Enclose the rounding decision.
    _,_,t = predicted(25,16)
    k1,k2 = [(2*blocks*u + UNIT//2)//UNIT for u in bounds(t)]
    require(k1==k2, "ambiguous rounding")
    return A*k1 + B*(blocks-k1)


def render_csv(fields, rows):
    f = io.StringIO()
    w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return f.getvalue()


def benchmark():
    summaries, winners = [], []
    for label,media in [("geometric",MATCHED),("air_glass",ASYMMETRIC)]:
        total = 0
        for n, best, words, count in exhaustive(LIMIT,media):
            total += count
            for word in words:
                short,long = exact_response(word,media)
                require(min(short,long)==best, "winner disagrees with score")
                winners.append(dict(ports=label,N=n,word=word,R_short=short,R_long=long))
            candidate = rounded_design(n//4) if n%4==0 else ""
            achieved = min(exact_response(candidate,media)) if candidate else None
            if candidate:
                require(achieved <= best, "construction beat exhaustive optimum")
            summaries.append(dict(ports=label,N=n,words=count,ties=len(words),
                                  best=best,witness=words[0],construction=candidate,
                                  achieved=achieved,optimal=achieved==best if candidate else ""))
        require(total==2**(LIMIT+1)-2, "unexpected total")
        print(f"{label}: {total:,} words, N={LIMIT}: {float(best):.10f}, {len(words)} winners.")
    return (render_csv(summaries[0].keys(),summaries),
            render_csv(winners[0].keys(),winners))


def controls():
    high_ports = Media(MATCHED.low,MATCHED.high,F(5,2),F(5,2))
    rows=[]
    for label,medium,word in [
        ("sorted",MATCHED,A*4+B),("interrupted",MATCHED,A*2+B+A*2),
        ("opposite_order",MATCHED,B+A*4),("all_A",MATCHED,A*5),
        ("all_B",MATCHED,B*5),("single_band",MATCHED,"HL"*10),
        ("air_glass_sorted",ASYMMETRIC,A*4+B),
        ("air_glass_optimum",ASYMMETRIC,"HHLHHHLHHHLHHLLHLLLH"),
        ("high_ports_AB",high_ports,A+B),("high_ports_BA",high_ports,B+A),
        ("tie_AB",MATCHED,A+B),("tie_BA",MATCHED,B+A)]:
        short,long = exact_response(word,medium)
        rows.append(dict(control=label,incident=medium.incident,substrate=medium.substrate,
                         word=word,R_short=short,R_long=long,worst=min(short,long)))
    require(rows[8]["R_long"] < rows[9]["R_long"], "port reversal missing")
    require(rows[10]["worst"] == rows[11]["worst"], "bottleneck tie missing")
    return render_csv(rows[0].keys(),rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="regenerate reference data")
    parser.add_argument("--proof-only",action="store_true",help="skip finite enumeration")
    args = parser.parse_args()
    paper = review.compute("proofs" if args.proof_only else "both")
    review.compare(paper)
    print("Verified the manuscript displays, release files and selected paper calculations.")
    updated = transition.check()
    rows = list(transition.summary(updated))
    circle, turns = circle_check.check(updated)
    exceptions = singles.replay()
    print(f"Verified {len(exceptions['examples'])} exact single-period examples.")
    independent = paper["II"]
    print("Ratio 2 standalone proof verified, 62-sign anchor, 13 exclusions and two return words.")
    data = {"audit_two.json":json.dumps(independent, indent=2)+"\n",
            "singles.json":json.dumps(exceptions, indent=2)+"\n",
            "circle.json":json.dumps(circle,indent=2)+"\n",
            "turns.csv":render_csv(turns[0].keys(),turns),
            "certificate.json":json.dumps(theorem(),indent=2)+"\n",
            "transition.json":json.dumps(updated,separators=(",", ":"))+"\n",
            "designs.csv":render_csv(rows[0].keys(),rows),
            "controls.csv":controls()}
    if not args.proof_only:
        data["finite.csv"], data["winners.csv"] = benchmark()
    for name,value in data.items():
        path = ROOT/"results"/name
        if args.write:
            path.parent.mkdir(exist_ok=True)
            path.write_text(value,encoding="utf8",newline="\n")
        else:
            require(path.read_text(encoding="utf8")==value, "stale result: "+name)
    print("Wrote reference files." if args.write else "Exact replay matches reference.")


if __name__ == "__main__":
    main()
