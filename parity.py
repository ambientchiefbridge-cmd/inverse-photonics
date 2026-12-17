"""Integer identities for the rational-period obstruction and the angular barriers."""
from optics import product as mul
from post import require, product


def trace(w, r):
    a, _, _, d = product(w, r, 1)
    return a+d


def identities():
    # All tested polynomial entries have degree at most seven. Eight distinct
    # evaluations therefore check the identities, including all coefficients.
    for r in range(1, 9):
        a = 1, -r, 1, r
        b = r, -r, 1, 1
        d = 0, r, 1, -1
        x = r-1, 2, -1, 2
        y = 0, 2*r, -1, r+1
        t = -r-1, 2, -r, 0
        require(mul(a, d) == mul(d, x) and mul(b, d) == mul(d, y), "basis change")
        require(mul(y, mul(x, x)) == tuple(2*r*u for u in t), "base run pair")
        require(trace("+++--", r) == -4*r*(r+1)*(r*r-r+1), "five-letter first trace")
        require(trace("++++-", r) == -2*r*(r+1)*(r*r+1), "five-letter second trace")
        require(trace("+++++--", r) == -4*r*(r+1)*(r*r+1)*(r*r-3*r+1),
                "seven-letter trace")
    a0, b0, m0 = (-1, 2, -1, 2), (0, 0, -1, 1), (-1, 2, 0, 0)
    require(mul(m0, a0) == m0 and mul(b0, b0) == b0 and
            mul(b0, m0) == (0, 0, 1, -2), "constant term")
    # The rescaled rows at even rational r reduce to these two matrices mod 2.
    e, f = (1, 1, 0, 0), (0, 0, 1, 1)
    for m in (e, f):
        for n in (e, f):
            require(mul(m, n) == m and m[0]+m[3] == 1, "odd trace product")


if __name__ == "__main__":
    identities()
    print("Basis, run identities and trace polynomials verified.")
