"""Prove the 16-vertex invariant polygon inequalities over an entire interval."""
from enclose import Box, Jet, ONE, TWO, UNIT

R_LIMIT = (727, 400)
SCALE = (13273, 10000)
P, Q = "++--", "+++-"


def cross(v, w):
    return v[0]*w[1] - v[1]*w[0]


def sub(v, w):
    return v[0]-w[0], v[1]-w[1]


def neg(v):
    return -v[0], -v[1]


def norm2(v):
    return v[0]*v[0] + v[1]*v[1]


def geometry(a, scale=SCALE):
    """a = sqrt(index ratio). Produces intervals or interval derivatives."""
    cast = Jet if isinstance(a, Jet) else lambda x: x
    one, two = cast(ONE), cast(TWO)
    inv = one / a
    c, s = (a+inv)/two, (a-inv)/two
    d = (one+c*c).sqrt()
    E = c*c + s*d
    # None selects the normalization where the Q projector sends p0 to q0.
    b = (d+c+a)/(two*d) if scale is None else cast(Box.ratio(*scale))
    z = d-c
    u = (a/(two*E)).sqrt()
    v = (E/(two*a*a*a)).sqrt()

    def step(sign, xy):
        x, y = xy
        if sign == "+":
            return u*(inv*x-y), u*(x+a*y)
        return v*(a*x-y), v*(x+inv*y)

    q, p = (b*a, b*z/a), (a, one)
    vertices, branches = [], []
    for sq, sp in zip(Q, P):
        vertices.extend((q, p))
        branches.extend((sq, sp))
        q, p = step(sq, q), step(sp, p)
    # The closing steps go to -q0 and -p0 by the exact four-step identities.
    # Only the other, strictly interior images require inequalities.
    other = [step("-" if sign == "+" else "+", w)
             for sign, w in zip(branches, vertices)]
    return vertices + list(map(neg, vertices)), other + list(map(neg, other))


def inside_bounds(vertices):
    """Strict convexity and outer radius / inradius < 5/4."""
    outer_sq = max(norm2(x).hi for x in vertices[:8])
    for j in range(8):
        v, w = vertices[j], vertices[j+1]
        e = sub(w, v)
        area = cross(v, w)
        if area.lo <= 0 or 16 * outer_sq * norm2(e).hi >= 25 * area.lo**2:
            return False
        for i, x in enumerate(vertices):
            if i not in (j, j+1) and cross(e, sub(x, v)).lo <= 0:
                return False
    return True


def margin(vertices, images, j, i):
    v = vertices[j]
    return cross(sub(vertices[j+1], v), sub(images[i], v))


def certify_cell(lo, hi, scale=SCALE):
    try:
        a = Box(lo, hi)
        vertices, images = geometry(a, scale)
        if not inside_bounds(vertices):
            return False
        derivatives = None
        center = None
        for j in range(8):
            for i in range(16):
                if margin(vertices, images, j, i).lo > 0:
                    continue
                if derivatives is None:
                    derivatives = geometry(Jet(a, ONE), scale)
                slope = margin(*derivatives, j, i).d
                # At a=1 the maps coincide and both send vertex i to i+2.
                # Here the exact zero boundary margin is handled by monotonicity.
                if lo == UNIT and (i+2) % 16 in (j,j+1):
                    if slope.lo <= 0:
                        return False
                    continue
                if center is None:
                    mid = (lo+hi)//2
                    center = geometry(Box(mid, mid), scale)
                bound = margin(*center, j, i) + slope * Box(lo-mid, hi-mid)
                if bound.lo <= 0:
                    return False
        return True
    except ValueError:
        # A wide enclosure can include a zero denominator. Subdivide it.
        return False


def prove(limit=R_LIMIT, scale=SCALE, max_depth=26):
    upper = Box.ratio(*limit).sqrt().hi
    if upper <= UNIT:
        raise ValueError("ratio must exceed one")
    todo = [(UNIT, upper, 0)]
    cells = []
    while todo:
        lo, hi, depth = todo.pop()
        if certify_cell(lo, hi, scale):
            cells.append((lo, hi, depth))
            continue
        if depth == max_depth or hi-lo <= 1:
            raise ArithmeticError(f"no certificate at ticks {lo}..{hi}, depth {depth}")
        mid = (lo+hi)//2
        todo.extend(((mid,hi,depth+1), (lo,mid,depth+1)))
    if (cells[0][0] != UNIT or cells[-1][1] != upper or
            any(a[1] != b[0] for a,b in zip(cells,cells[1:]))):
        raise ArithmeticError("coverage gap")
    return cells


if __name__ == "__main__":
    cells = prove()
    print("Verified continuous polygon certificate", R_LIMIT, "cells", len(cells),
          "max depth", max(c[-1] for c in cells))
