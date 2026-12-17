"""Check the specific TeX displays in this release against recomputed results.

This is a deliberately narrow source check, not a TeX parser. The bundle manifest
also detects changes to prose, figures or PDF beyond these mathematical checks.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent
STEMS = ("mirror", "rotation", "blocks", "checks", "refs")
FILES = tuple("manuscript/"+stem+".tex" for stem in STEMS) + (
    "manuscript/coding.pdf", "manuscript/returns.pdf", "output/pdf/aperiodic-mirror.pdf")
MANIFEST = "results/paper.sha256"


def require(ok, subject):
    if not ok:
        raise ArithmeticError("Manuscript mismatch: "+subject)


def manifest(root=ROOT):
    lines = []
    for name in FILES:
        data = (root/name).read_bytes()
        if name.endswith(".tex"):
            data = data.replace(b"\r\n", b"\n")
        lines.append(sha256(data).hexdigest()+"  "+name+"\n")
    return "".join(lines)


def sources(root=ROOT):
    return {stem:(root/"manuscript"/(stem+".tex")).read_text("utf8") for stem in STEMS}


def compact(text):
    return "".join(text.split())


def unique(text, before, after):
    require(text.count(before)==1, "missing or duplicate "+before)
    tail = text.split(before)[1]
    require(after in tail, "missing "+after)
    return tail.split(after,1)[0]


def equation(text, name):
    return compact(unique(text, r"\begin{equation}\label{"+name+"}", r"\end{equation}"))


def table(text, name):
    tab = unique(text, r"\label{"+name+"}", r"\end{table}")
    body = unique(tab, r"\midrule", r"\bottomrule")
    return [line.split("&") for line in compact(body).split(r"\\") if line]


def percent(x):
    y = round(F(x)*10000)
    return f"{y//100}.{y%100:02}"


def check_sources(data, docs):
    # Only unescaped percent signs start comments in this paper.
    tex, rot, blocks, finite = (re.sub(r"(?<!\\)%[^\n]*", "", docs[k])
                                for k in STEMS[:4])
    require(re.findall(r"\\input\{([^}]+)\}",tex) == list(STEMS[1:]), "input order")
    theorem = unique(tex, r"\begin{theorem}\label{thm}", r"\end{theorem}")
    require(r"Set$f=(1+t)/2$and$\omega=(3+t)/14$." in compact(theorem),
            "rotation step or cut")
    require(equation(theorem,"code")==compact(
        r"s_i=\begin{cases}+1,&\fr{\theta+i\omega}<f,\\-1,&\text{otherwise},\end{cases}"
        r"\quad i=0,1,\ldots,\qquad\text{cell }i=\begin{cases}H,&(-1)^i s_i=1,\\L,&(-1)^i s_i=-1.\end{cases}"),
        "half-open arc or material parity")
    if "I" in data:
        one = data["I"]
        a,b = one["rate"]
        c,d = one["slope"]
        box = unique(rot,r"\label{firstbox}",r"\end{certificate}")
        require(compact(unique(box,r"\begin{aligned}",r"\end{aligned}"))==
                a+r"&\le\tau\le"+b+r",\\"+c+r"&\le\mu\le"+d+".", "first rate or slope")
        l,h = one["turn_preliminary"]
        turn = unique(rot,r"\label{turnloc}",r"\end{certificate}")
        require(compact(unique(turn,r"\[",r"\]"))==l+r"\le\omega\le"+h+".",
                "preliminary turn")
        from angular import exclusions
        rows = []
        for word, lifts in exclusions(1):
            cols = [word,"".join(map(str,lifts))]
            rows.append([r"\texttt{"+x+"}" for x in cols]+[one["losses"][word]])
        require(len(rows)==5 and table(rot,"losses")==rows,"Table 1 words, lifts or losses")
    if "II" in data:
        two = data["II"]
        a,b = two["rate"]
        want = r"\begin{aligned}t&\ge"+a+r",\\t&\le"+b+r".\end{aligned}"
        require(equation(theorem,"ratebox")==want,"ordered rate inequalities")
        require(F(a)<F(b)<F(a)+F(3,10**34) and
                r"within$3\cdot10^{-34}$of$"+a+"$" in compact(tex),"abstract rate")
        witness = two["upper_witness"]
        def fixed(i,places):
            x = F(i*10**places,witness["scale"])
            require(0<x<10**places and x.denominator==1,"display precision")
            return "0."+str(x.numerator).zfill(places)
        (ul,uh),(vl,vh) = [[fixed(z,11) for z in pair] for pair in witness["rectangle"]]
        u,v = [fixed(z,34) for z in witness["proposals"]]
        require(equation(blocks,"uv")==r"\begin{aligned}u_L="+ul+r"&<u<"+uh+
                r"=u_H,\\v_L="+vl+r"&<v<"+vh+r"=v_H.\end{aligned}","support rectangle")
        require(r"\begin{aligned}u_0&="+u+r",\\v_0&="+v+r".\end{aligned}" in compact(blocks),
                "upper proposals")
        require(equation(blocks,"exclude")==
                r"(1+\eta)u_H^kv_H^jF_wL^\circ\subset\operatorname{int}K.","exclusion inequality")
        w = two["exclusion_witness"]
        anchor = "".join(two["blocks"])
        require(anchor==w["anchor"] and len(anchor)==62 and w["depth"]==28 and
                two["vertices"]==[650,66,80] and
                r"g=u_L^{43}v_L^{19}" in compact(blocks) and
                r"\eta=16g4^{62}/|a'|<1.30\cdot10^{-6}" in compact(blocks) and
                r"c_K=10^{-308},\qquadc_L=|g/a'|10^{-308}" in compact(blocks) and
                "After28roundsthetwohullshave66and80vertices." in compact(blocks),
                "anchor, error bound, depth or scales")
        for name,power,row in zip(("A","B"),(16,18),two["conjugates"],strict=True):
            x,y,z,t = map(str,row)
            line = (r"2^{-"+str(power)+r"}Z^{-1}F_"+name+r"Z&=\begin{pmatrix}"+
                    x+"&"+y+r"\\"+z+"&"+t+r"\end{pmatrix}")
            require(compact(blocks).count(line)==1,"conjugate "+name)
    if "finite" in data:
        results = data["finite"]
        require(r"\texttt{"+results["phase_zero"]+"}" in tex,"phase-zero prefix")
        rows = []
        for n in (4,8,12,16):
            row = [str(n),f"{2**n:,}"]
            for sub in ("1","3/2"):
                r = results[sub][n-1]
                row.extend([percent(r["prefix"]),percent(r["optimum"]),str(len(r["ties"]))])
            rows.append(row)
        require(table(finite,"table:finite")==rows,"Table 2 reflectances or ties")


def check_paper(data, root=ROOT):
    check_sources(data, sources(root))
    require(manifest(root)==(root/MANIFEST).read_text("ascii"),"source, figure or PDF digest")
