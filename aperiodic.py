"""Read a slice of a certified phase-zero aperiodic optimum. Index zero is substrate side."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from circle_check import farey


def certificate(p, q):
    if not p > q > 0:
        raise ValueError("expected p > q > 0")
    path = Path(__file__).resolve().parent/"results"/"circle.json"
    data = json.loads(path.read_text(encoding="utf8"))
    row = data["rotations"].get(str(F(p, q)), {})
    if "alignment" not in row:
        raise ValueError("no stored aperiodic certificate for this ratio")
    cert = row["alignment"]
    lo, hi = map(F, cert["aligned_turn"])
    parents = farey(lo, hi)
    if list(map(str, parents)) != cert["farey"] or parents[1].denominator != cert["prefix"]:
        raise ArithmeticError("invalid prefix certificate")
    return cert


def slice_at(cert, start, count):
    """Use exact floors at both endpoints. Return signs and physical materials."""
    d, j = cert["distance"], cert["wraps"]
    if count <= 0 or start < 0 or start+count > cert["prefix"]:
        raise ValueError(f"require positive length in cells [0,{cert['prefix']})")
    lo, hi = map(F, cert["aligned_turn"])

    def floor(i):
        a, b = i*lo.numerator//lo.denominator, i*hi.numerator//hi.denominator
        if a != b:
            raise ArithmeticError("ambiguous phase")
        return a

    signs, materials = [], []
    for i in range(start, start+count):
        value = floor(i)-floor(i-d)-j
        if value not in (0, 1):
            raise ArithmeticError("invalid floor difference")
        signs.append("+" if value else "-")
        materials.append("H" if value == (i+1) % 2 else "L")
    return "".join(signs), "".join(materials)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("p", "q", "count"):
        parser.add_argument(arg, type=int)
    parser.add_argument("--start", type=int, default=0)
    args = parser.parse_args()
    try:
        cert = certificate(args.p, args.q)
        signs, materials = slice_at(cert, args.start, args.count)
    except (ArithmeticError, ValueError) as e:
        parser.error(str(e))
    print("Certified prefix length", cert["prefix"])
    print("Signs    ", signs)
    print("Materials", materials)
