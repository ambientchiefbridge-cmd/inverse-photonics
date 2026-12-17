"""Regenerate a search for the high-contrast failures of the candidate formula.

This is a restricted witness search, not the upper proof. The search checks only
one P count for each Q count. A failure to find a witness proves nothing.
"""
from periods import periodic_rates, predicted
from polygon import P,Q
from enclose import UNIT


def find_witness(p,q,limit=100):
    _,_,target = predicted(p,q)
    for i in range(1,limit+1):
        # d=2i+1, length=4i+4j+5. Choose the largest j for which the short
        # rate exceeds the upper enclosure of the proposed normalized rate.
        j = ((2*i+1)*UNIT - (4*i+5)*target.hi - 1)//(4*target.hi)
        if j<0:
            continue
        w = Q*i + "+++--" + P*j
        x,y,t = periodic_rates(w,p,q)
        if min(x.lo,y.lo) > t.hi:
            return i,j,len(w)
    return None


if __name__=="__main__":
    for p,q in [(727,400),(909,500),(37,20),(2,1)]:
        print(f"{p}/{q}",find_witness(p,q))
