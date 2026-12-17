"""Rigorous bounds on the asymptotic rate and verification outside its range."""
from enclose import Box, ONE, TWO, log_positive
from polygon import P, Q


def physical(signs):
    """Substrate first. Odd positions use the indicated sign, even ones flip it."""
    if set(signs) - set("+-"):
        raise ValueError("unknown sign")
    return "".join("H" if (s=="+") == (i%2==0) else "L"
                   for i,s in enumerate(signs))


def predicted(p,q):
    """h, g, and predicted optimum per cell in units of h."""
    if not (p>q>0):
        raise ValueError("need high/low ratio > 1")
    a = Box.ratio(p,q).sqrt()
    c, s = (a + ONE/a) / TWO, (a - ONE/a) / TWO
    h = log_positive(a)
    g = log_positive(c*c + s*(c*c+ONE).sqrt())
    return h, g, h/(Box.ratio(4)*h-g)


def trace_data(word,p,q):
    """Integer representative of the signed product with det=(2*p*q)**N."""
    if not word or set(word)-set("+-") or not (p>q>0):
        raise ValueError("invalid period or contrast")
    a,b,c,d = 1,0,0,1
    for s in word:
        i,j = (q,p) if s=="+" else (p,q)
        a,b,c,d = i*a-p*c, i*b-p*d, q*a+j*c, q*b+j*d
    det = (2*p*q)**len(word)
    if a*d-b*c != det:
        raise ArithmeticError("period determinant mismatch")
    return (a+d)**2, det


def periodic_rates(word,p,q):
    """Both limiting exponents divided by h, per cell of the signed period."""
    h,_,target = predicted(p,q)
    n = len(word)
    tr2, det = trace_data(word,p,q)
    x = Box.ratio(abs(word.count("+")-word.count("-")), n)
    if tr2 <= 4*det:
        y = Box.ratio(0)
    else:
        u = Box.ratio(tr2,det)
        eigen_sq = (u-TWO+(u*(u-Box.ratio(4))).sqrt())/TWO
        y = log_positive(eigen_sq)/(Box.ratio(2*n)*h)
    return x,y,target


def counterexamples():
    # Each length is odd. Doubling in SIGN space returns the toggling frame
    # to its starting orientation. The actual word has twice the length.
    for p,q,i,j in [(909,500,89,25), (2,1,13,3)]:
        w = Q*i + "+++--" + P*j
        x,y,t = periodic_rates(w,p,q)
        if min(x.lo, y.lo) <= t.hi:
            raise ArithmeticError("counterexample does not prove strict violation")
        yield p,q,w,x,y,t


if __name__ == "__main__":
    for p,q,w,x,y,t in counterexamples():
        print(p,q,len(w),x.approx(),y.approx(),t.approx())
