"""Draw the two vector diagrams with ReportLab. No proof decision uses a plot."""
from fractions import Fraction as F
from pathlib import Path
import json
import math
import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

here = Path(__file__).resolve().parent
proof = json.loads((here.parent/"results"/"review.json").read_text(encoding="utf8"))
for name, file in [("VR", "Vera.ttf"), ("VB", "VeraBd.ttf")]:
    pdfmetrics.registerFont(TTFont(name, str(Path(reportlab.__file__).parent/"fonts"/file)))

ink, blue, rust = map(HexColor, ["#172d40", "#155974", "#954321"])
pale, peach, rule, white = map(HexColor, ["#dfedf3", "#f6e4d6", "#acbdc6", "#ffffff"])


def txt(x, y, value, size=9, color=ink, bold=False, center=True):
    c.setFont("VB" if bold else "VR", size)
    c.setFillColor(color)
    (c.drawCentredString if center else c.drawString)(x, y, str(value))


def rect(x, y, w, h, color):
    c.setFillColor(color)
    c.rect(x, y, w, h, stroke=0, fill=1)


def line(x, y, X, Y, color=ink, thickness=.7):
    c.setStrokeColor(color)
    c.setLineWidth(thickness)
    c.line(x, y, X, Y)


def arrow(x, y, X, Y, color):
    ang = math.atan2(Y-y, X-x)
    p = c.beginPath()
    p.moveTo(X, Y)
    for a in (ang+.38, ang-.38):
        p.lineTo(X-7*math.cos(a), Y-7*math.sin(a))
    p.close()
    c.setFillColor(color)
    c.drawPath(p, fill=1, stroke=0)


c = Canvas(str(here/"coding.pdf"), pagesize=(440, 150), invariant=True)
c.setTitle("From rotation phases to physical cells")
c.setAuthor("Anonymous")
omega = F(proof["II"]["turn"][0])
f = 7*omega-1
x0, span = 62, 368
split = x0+float(f)*span
txt(2, 111, "Phase", 8.7, ink, True, False)
rect(x0, 105, split-x0, 19, pale)
rect(split, 105, x0+span-split, 19, peach)
txt((x0+split)/2, 111, "Plus", 9, blue, True)
txt((split+span+x0)/2, 111, "Minus", 9, rust, True)
for x, label in [(x0, "0"), (split, "f"), (x0+span, "1")]:
    line(x, 103, x, 125)
    txt(x, 92, label, 8.6, ink, True)
for i in range(8):
    pos = (i*omega) % 1
    col = blue if pos < f else rust
    x = x0+span*float(pos)
    line(x, 125, x, 132, col)
    c.setFillColor(col)
    c.circle(x, 125, 2.15, stroke=0, fill=1)
    txt(x, 136, i, 9.3, col, True)
line(2, 82, 438, 82, rule, .45)
for y, t in [(65, "Cell"), (43, "Sign"), (15, "Material")]:
    txt(2, y, t, 8.7, ink, True, False)
for i, ch in enumerate(proof["finite"]["phase_zero"][:16]):
    x = x0+23*i
    pos = i*omega % 1
    s = pos < f
    if (ch == "H") != (s == (i%2 == 0)):
        raise ArithmeticError("incorrect sign code")
    txt(x+11.5, 65, i, 8.7)
    rect(x+.3, 37, 22.4, 21, pale if s else peach)
    txt(x+11.5, 43, "+" if s else "−", 12, blue if s else rust, True)
    rect(x+.3, 8, 22.4, 22, ink if ch == "H" else pale)
    txt(x+11.5, 15, ch, 9.3, white if ch == "H" else ink, True)
c.save()

# Compute the exact return labels and the common suffix from the graph itself.
data = proof["II"]
fork, edges = data["fork"], set(data["windows"])
paths = []
for first in ("-", "+"):
    label = first
    v = fork[1:]+first
    while v != fork:
        add, = [s for s in "+-" if v+s in edges]
        v = v[1:]+add
        label += add
    paths.append(label)
short, long = paths
if short != "-++--"+"+++-"*6 or long != "+++-"+short:
    raise ArithmeticError("bad return labels")
c = Canvas(str(here/"returns.pdf"), pagesize=(440, 130), invariant=True)
c.setTitle("First-return paths through the overlap graph")
c.setAuthor("Anonymous")
for y, col in [(108, blue), (66, ink), (24, rust)]:
    line(86, y, 354, y, col, 1.3)
    if y == 66:
        arrow(90, y, 80, y, col)
    else:
        arrow(348, y, 357, y, col)
for x, X in [(73, 86), (367, 354)]:
    for y, col in [(108, blue), (24, rust)]:
        line(x, 66, X, y, col, 1.3)
    line(x, 66, X, 66, ink, 1.3)
    c.setFillColor(ink)
    c.circle(x, 66, 5.5, stroke=0, fill=1)
txt(31, 63, "Fork", 10, ink, True)
txt(406, 63, "Merge", 10, ink, True)
txt(220, 115, "1 edge     −", 9.5, blue, True)
txt(220, 75, "28 common edges", 9.5, ink, True)
txt(220, 50, "++−−   followed by six copies of   +++−", 9.2, ink)
txt(220, 8, "5 edges     +++−−", 9.5, rust, True)
c.save()
