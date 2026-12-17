"""Exact Laurent polynomial identities for the two boundary orbits.

A term (k,j) denotes a**k * D**j. Reduce D**2 to 1+((a+1/a)/2)**2.
No symbolic algebra dependency and no substitutions at sample contrasts.
"""
from fractions import Fraction as F


def plus(x, y):
    z = x.copy()
    for key, v in y.items():
        z[key] = z.get(key, 0) + v
    return {k:v for k,v in z.items() if v}


def scale(x, t):
    return {k:t*v for k,v in x.items() if t*v}


def mul(x, y):
    z = {}
    for (i,j), v in x.items():
        for (k,l), w in y.items():
            if j+l == 2:
                for d,p in [(-2, F(1,4)), (0, F(3,2)), (2, F(1,4))]:
                    z = plus(z, {(i+k+d,0):v*w*p})
            else:
                z = plus(z, {(i+k,j+l):v*w})
    return z


def check_blocks(a,inv,c,s,D):
    # X = -product(++--), Z = -product(+---). Clear the denominator D in
    # the second expression using sinh(g) = s*D.
    a2,inv2 = mul(a,a),mul(inv,inv)
    c2 = scale(plus(a2,inv2),F(1,2))
    s2 = scale(plus(a2,scale(inv2,-1)),F(1,2))
    X = (c2,mul(a,s2),mul(inv,s2),c2)
    Z = (mul(c,inv),mul(a2,s),mul(inv2,s),mul(c,a))
    one = {(0,0):F(1)}
    for word,expected in [("++--",X),("+---",Z)]:
        x,y,z,w = one,{}, {},one
        for ch in word:
            u,v = (inv,a) if ch=="+" else (a,inv)
            x,y,z,w = (plus(mul(u,x),scale(z,-1)),plus(mul(u,y),scale(w,-1)),
                       plus(x,mul(v,z)),plus(y,mul(v,w)))
        if tuple(scale(m,F(-1,4)) for m in (x,y,z,w)) != expected:
            raise ArithmeticError("physical motif identity failed")
    # C^4 - S^2 D^2 = 1 is used for strictness of the skew comparison.
    if plus(mul(mul(c,c),mul(c,c)),scale(mul(mul(s,s),mul(D,D)),-1)) != one:
        raise ArithmeticError("strictness identity failed")


def check():
    a, inv, D = [{key:F(1)} for key in [(1,0), (-1,0), (0,1)]]
    c = scale(plus(a,inv), F(1,2))
    s = scale(plus(a,scale(inv,-1)), F(1,2))
    check_blocks(a,inv,c,s,D)
    z = plus(D,scale(c,-1))
    E = plus(mul(c,c),mul(s,D))
    for word, vector, lam in [
            ("++--", (a, {(0,0):F(1)}), mul(a,a)),
            ("+++-", (a, mul(z,inv)), E)]:
        x,y = vector
        for ch in word:
            u,v = (inv,a) if ch == "+" else (a,inv)
            x,y = plus(mul(u,x),scale(y,-1)), plus(x,mul(v,y))
        # The common scalar (1/sqrt(2))**4 was left out of the steps.
        for actual, base in zip((x,y),vector):
            if actual != scale(mul(lam,base),-4):
                raise ArithmeticError("four-step identity failed for " + word)
    if mul(E,plus(mul(c,c),scale(mul(s,D),-1))) != {(0,0):F(1)}:
        raise ArithmeticError("reciprocal eigenvalue identity failed")


if __name__ == "__main__":
    check()
    print("Exact polynomial identities verified.")
