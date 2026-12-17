"""Separate arithmetic checks for the ratio-two manuscript.

Run from the release root with python -I -S referee_check.py.
Reads results/review.json for proposed vertices and reference outputs.
Uses right multiplication, a Graham scan, a positive-term logarithm series,
and Gaussian-integer amplitudes. No imports from the proof programs.
"""
import json
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from itertools import product

ref = json.loads(Path("results/review.json").read_text(encoding="utf8"))
I, II = ref["I"], ref["II"]
P = (1,-2,1,2)
D = (2,-2,1,1)
Q, T = "+++-", "-++--"
A, B = Q*6+T, Q*7+T
C, E = A+B+B, A+B+B+B
base = 10**11
ul, uh, vl, vh = 46503224280, 46503224282, 37867786277, 37867786279
forbid = ["-+-","---","++++","+-++-","-++-+","--+++--","+++--+++","-++--++-"]
forbid += ["--"+Q*i+"+++--" for i in range(1,5)] + ["+-"+Q*6+"+"]
mixed = ["+++--++-","-++--+++"]


def test(ok, what):
    if not ok:
        raise ArithmeticError(what)


def mul(m,n):
    a,b,c,d = m
    i,j,k,l = n
    return a*i+b*k, a*j+b*l, c*i+d*k, c*j+d*l


def matrix(word):
    test(set(word)<=set("+-"), "alphabet")
    # Right multiplication, reading backwards, unlike the released verifier.
    m = (1,0,0,1)
    for letter in word[::-1]:
        m = mul(m, P if letter=="+" else D)
    a,b,c,d = m
    test(a*d-b*c==4**len(word), "determinant")
    return m


def hull(ps):
    # Graham scan about the lowest point. Opposite rays cannot occur here.
    pts = sorted(set(ps))
    x,y = min(pts,key=lambda p:(p[1],p[0]))
    def ang(t):
        i,j = t[0]-x,t[1]-y
        return (0,0,i) if j==0 else (1,F(-i,j),j)
    h = []
    for a,b in sorted(pts,key=ang):
        while len(h)>1:
            i,j = h[-2]
            k,l = h[-1]
            if (k-i)*(b-j)>(l-j)*(a-i):
                break
            h.pop()
        h.append((a,b))
    return h


def facets(h):
    test(set(h)=={(-x,-y) for x,y in h} and len(set(h))==len(h)>=4,"symmetry")
    out = []
    for (x,y),(X,Y) in zip(h,h[1:]+h[:1]):
        i,j,r = Y-y,x-X,x*Y-y*X
        test(r>0 and all(i*a+j*b<=r for a,b in h), "support")
        out.append((i,j,r))
    return out


def ratio(inner,outer,m):
    # Largest pairing of an inner facet with a mapped input point.
    a,b,c,d = m
    best,den = 0,1
    for x,y,z in outer:
        X,Y = a*x+b*y,c*x+d*y
        for i,j,k in inner:
            num = i*X+j*Y
            if num*den>best*k*z:
                best,den = num,k*z
    return F(best,den)


def exact_orbit(seed,depth,transpose):
    # After step d each point represents its integer coordinates divided by base**d.
    x,y = seed
    h = [(x,y),(-x,-y)]
    for _ in range(depth):
        new = [(base*x,base*y) for x,y in h]
        for (a,b,c,d),s in [(P,ul),(D,vl)]:
            if transpose:
                b,c = c,b
            new.extend((s*(a*x+b*y),s*(c*x+d*y)) for x,y in h)
        h = hull(new)
    return h


def scalar(w,u,v):
    return F(u**w.count("+")*v**w.count("-"),base**len(w))


def alternate(anchor,depth):
    # Normalize N((a,c))=1, take the row g/a*(a,b). Only entry (2,2)
    # of g*F - (a,c)^T g/a*(a,b) can be nonzero, equal to g*det(F)/a.
    a,b,c,d = matrix(anchor)
    g = scalar(anchor,ul,vl)
    err = 16*g*4**len(anchor)/abs(a)
    raw_k = exact_orbit((a,c),depth,False)
    raw_l = exact_orbit((a,b),depth,True)
    primal, dual = facets(raw_k), facets(raw_l)
    common = (1+err)*base**(2*depth)*abs(a)/g
    norms = {w:ratio(primal,dual,matrix(w))*common*scalar(w,uh,vh) for w in forbid+mixed}
    if anchor==A+B and depth==28:
        saved=II["exclusion_witness"]
        test(saved["anchor"]==anchor and saved["depth"]==depth and F(saved["eta"])==err,"anchor data")
        for key,raw,factor in [("primal",raw_k,F(1,base**depth)),("dual",raw_l,abs(g/a)/base**depth)]:
            test(sorted(map(tuple,saved[key]))==sorted(raw) and F(saved[key+"_scale"])==factor,
                 "saved "+key)
        test(norms=={w:F(v) for w,v in saved["ratios"].items()},"all exclusion ratios")
    failed = [w for w in forbid if norms[w]>=1]
    worst = max(forbid,key=norms.get)
    print("Anchor",len(anchor),"depth",depth,"facets",len(primal),len(dual),
          "error %.8g"%float(err),"excluded",len(forbid)-len(failed),"of 13",
          "tightest",worst,"slack %.10g"%float(1-norms[worst]),"failed",failed)
    return norms


scale = 10**86
bits = 235


def ln_small(x):
    # 1<=x<=2. Sum -log(1-z), z=1-1/x <= 1/2. At each step the
    # integer power proxy is low by <2 ticks. Each term loses <3 ticks.
    test(1<=x<=2,"log domain")
    p,q = x.numerator-x.denominator,x.numerator
    value,power = 0,scale
    for i in range(1,bits+1):
        power = power*p//q
        value += power//i
    return F(value,scale),F(value+3*bits,scale)+F(1,1<<bits)


ln2 = ln_small(F(2))


def lg(x):
    # Multiplicative argument reduction. This avoids both released log schemes.
    test(x>0,"nonpositive log")
    n=0
    while x<1:
        x *= 2
        n -= 1
    while x>=2:
        x /= 2
        n += 1
    l,h=ln_small(x)
    return n+l/ln2[1], n+h/ln2[0]


def point(w):
    m=matrix(w)
    q,n=abs(m[0]+m[3]),len(w)
    r=isqrt((q*q-4**(n+1))*scale**2)
    rho=F(q*scale+r,scale*(2<<n))
    y=2*lg(rho)[0]/n
    Y=2*lg(rho+F(1,scale*(2<<n)))[1]/n
    return F(w.count("+")-w.count("-"),n),y,Y


def interp(left,right):
    x,y,yy=point(left)
    X,Y,YY=point(right)
    test(x<y and X>YY and x<X and y>YY, "trial periods")
    def height(w,h):
        return (X*w-x*h)/(X-x+w-h)
    return height(y,Y), height(yy,YY), (y-YY)/(X-x), (yy-Y)/(X-x)


def slope_bound(left,right,upper):
    x,y,_=point(left)
    X,Y,_=point(right)
    test(x<upper<X,"slope bracket")
    return (y-upper)/(upper-x),(upper-Y)/(X-upper)


def contains(saved,lo,hi,what):
    l,h=map(F,saved)
    test(l<=lo<=hi<=h,what)


def trial2():
    # Independent construction with Graham scan and direct support ratios.
    S=10**48
    u0=F("0.4650322428091312045395908415361865")
    v0=F("0.3786778627770967925817618091994799")
    h=[(-S,0),(S,0)]
    def trunc(x):
        return x//S if x>=0 else -(abs(x)//S)
    for _ in range(400):
        pts=list(h)
        for (a,b,c,d),s in [(P,u0),(D,v0)]:
            z=int(s*S)+1000
            pts.extend((trunc(z*(a*x+b*y)),trunc(z*(c*x+d*y))) for x,y in h)
        new=hull(pts)
        if new==h:
            break
        h=new
    test(len(h)==650, "second upper hull")
    edges=facets(h)
    outer=[(x,y,1) for x,y in h]
    slack=[1-f*ratio(edges,outer,m) for f,m in [(u0,P),(v0,D)]]
    test(min(slack)>0,"second upper polygon failure")
    saved=II["upper_witness"]
    test(saved["scale"]==S and sorted(map(tuple,saved["polygon"]))==sorted(h),"saved upper polygon")
    test(list(map(F,saved["relative_slack"]))==slack,"upper slacks")
    test(saved["proposals"]==[u0*S,v0*S] and saved["rectangle"]==
         [[ul*S//base,uh*S//base],[vl*S//base,vh*S//base]],"upper inputs")
    a,b=lg(2*u0)
    c,d=lg(2*v0)
    test(a>d and b<0,"upper weights")
    top=max(-(p+q)/(1+p-q) for p,q in product((a,b),(c,d)))
    low=interp(C+C+E,C+E)[0]
    m,M=slope_bound(C+C+E,C+E,top)
    contains(II["rate"],low,top,"second rate")
    test(top<F(II["rate"][1]),"strict upper inequality for mutation test")
    contains(II["slope"],m,M,"second slope")
    test(F("0.29635")<m<M<F("0.29637"), "reported support")
    for sign,l,r in [(1,ul,uh),(-1,vl,vh)]:
        candidates=[s*sign-(1+s)*t for s,t in product((m,M),(low,top))]
        test(2*lg(F(2*l,base))[1]<min(candidates)
             and max(candidates)<2*lg(F(2*r,base))[0], "scalar rectangle")
    print("Proof II rate and slope enclosed. Width %.8g. Upper polygon slacks"%float(top-low),
          [float(t) for t in slack])
    return low,top


def outer_turn(lo,hi,losses):
    lift={"-+-":"011","+-++-":"00111","++++":"0000",
          "+++--+++":"00000111","-++--++-":"01111222"}
    f,g=(1+lo)/2,(1+hi)/2
    cuts=[]
    for w,seq in lift.items():
        l,r=[],[]
        cap=len(w)*ln2[1]/(2*10**17*losses[w])
        for s,b in zip(w,map(int,seq),strict=True):
            l.append(b+(0 if s=="+" else g))
            r.append(b+(f if s=="+" else 1))
        test(min(v-u for u,v in zip(l,r))>cap,"empty sign strip")
        ends=[(F(r[j]-l[i]-cap)/(j-i),j>i) for i,j in product(range(len(w)),repeat=2) if i!=j]
        left=max(v for v,upper in ends if not upper)
        right=min(v for v,upper in ends if upper)
        test(left<right,"empty deletion")
        cuts.append((left,right))
    # Check union components independently of the original repeated subtraction.
    merged=[]
    for l,r in sorted(cuts):
        if not merged or l>=merged[-1][1]:
            merged.append([l,r])
        else:
            merged[-1][1]=max(r,merged[-1][1])
    test(len(merged)==2 and merged[0][0]<0 and merged[1][1]>F(1,2),"turn not isolated")
    return merged[0][1],merged[1][0]


def trial1():
    lo,hi,alpha,aaa=interp(C,E)
    top=hi+F(1,10**17)/(1+alpha)
    m,M=slope_bound(C,E,top)
    contains(I["rate"],lo,top,"first rate")
    contains(I["slope"],m,M,"first slope")
    x,y,Y=point(C)
    beta=y+alpha*x+F(1,10**17)
    vertices=list(map(tuple,I["trial_vertices"]))
    test(len(vertices)==266,"first polygon")
    edges=facets(vertices)
    outer=[(a,b,1) for a,b in vertices]
    losses={w:F(d) for w,d in I["losses"].items()}
    # Test the true exponential by comparing logarithms. No release weight routine.
    for w,d in {**losses,"+":F(0),"-":F(0)}.items():
        n,k=len(w),w.count("+")-w.count("-")
        val=ratio(edges,outer,matrix(w))
        bound=lg(val)[1]+(max(alpha*k,aaa*k)-n*beta)/2-n
        test(bound<lg(1-d)[0],"bad support "+w)
    turn=outer_turn(lo,top,losses)
    contains(I["turn_preliminary"],*turn,"outer step")
    contains(I["turn_preliminary"],*outer_turn(*map(F,I["rate"]),losses),"printed turn inputs")
    L,H=map(F,I["turn_preliminary"])
    f,g=map(lambda t:(1+F(t))/2,I["rate"])
    letters=[]
    for i in range(-260,268):
        if i in (0,7):
            letters.append("?")
            continue
        a,b=sorted([i*L,i*H])
        k=a//1
        test(k<a<=b<k+1 and (b<k+f or a>k+g),"cut crossing")
        letters.append("+" if b<k+f else "-")
    c="".join(letters)
    test(c==I["alignment"]["context"],"wrong context")
    r=matrix(c.replace("?","-",1).replace("?","+"))
    for s,delta,lower in [("+",-2,"0.02299698"),("-",2,"0.00018282")]:
        old=matrix(c.replace("?",s))
        ix=max(range(4),key=lambda i:abs(old[i]))
        scale=F(r[ix],old[ix])
        err=max(abs(b-scale*a) for a,b in zip(old,r))/abs(old[ix])
        factor=scale-20000*err
        test(lg((1+F(lower))/factor)[1]<min(delta*m,delta*M)/2,"replacement")
    test(2*H<f<=g<3*L and H<1-g<=1-f<2*L,"run lengths")
    print("Proof I supports, five losses, turn interval, both replacements and run lengths passed.")
    # Retain the version 1.0 eight-place negative control.
    coarse={w:F(d[:10]) for w,d in I["losses"].items()}
    l,r=outer_turn(*map(F,I["rate"]),coarse)
    test(r>H,"eight-place version 1.0 control")
    print("Using 8-place losses instead, outward overhangs of step relative to print:",
          "%.7g %.7g"%(float(L-l),float(r-H)))


def conjugate(w,z,power):
    a,b,c,d=z
    m=mul(mul((d,-b,-c,a),matrix(w)),z)
    s=(a*d-b*c)*2**power
    test(all(x%s==0 for x in m),"conjugation")
    return [x//s for x in m]


def combinatorics(low,high):
    for i,j in product((2,3),(1,2)):
        w="+"*i+"-"*j
        c=conjugate(w,(0,2,2,-1),j+1)
        test(c==I["reduced_runs"][w] and [v%2 for v in c]==
             ([1,1,0,0] if j==1 else [0,0,1,1]),"run parity")
    # Do not use a suffix test or the library graph function.
    valid={""}
    for _ in range(27):
        valid={v+s for v in valid for s in "+-" if not any(w in v+s for w in forbid)}
    test(len(valid)==34 and valid==set(II["windows"]) and set(forbid)==set(II["excluded"]),"language")
    nodes={w[:-1] for w in valid}
    test(len(nodes)==33 and nodes=={w[1:] for w in valid},"nodes")
    fork,=[u for u in nodes if u+"+" in valid and u+"-" in valid]
    used=set()
    for label in (T+6*Q,Q+T+6*Q):
        u=fork
        for idx,s in enumerate(label):
            test((idx==0 or u!=fork) and u+s in valid,"return")
            used.add(u+s)
            u=u[1:]+s
        test(u==fork,"loop")
    test(used==valid,"hidden edge")
    bvals=[(29*t-11)/(2-4*t) for t in (low,high)]
    contains(II["fraction_B_by_blocks"],*bvals,"proportion")
    rights,lefts=[],[]
    for i,w in enumerate((A,B)):
        m=matrix(w)
        test(all(v*m[0]>0 for v in m),"block positivity")
        a,b,c,d=map(abs,m)
        rights.extend(F(c+d*r,a+b*r) for r in map(F,["0.5364","0.5366"]))
        lefts.extend(F(b+d*l,a+c*l) for l in map(F,["1.119","1.122"]))
        z=conjugate(w,(2,0,1,2),16+2*i)
        test(z==II["conjugates"][i] and [v%2 for v in z]==[0,1,0,1],"block parity")
        for n,sign in enumerate(w,2):
            seg=[]
            for p in bvals:
                t=(11+2*p)/(29+4*p)
                omega=(3+t)/14
                f=(1+t)/2
                delta=1/(29+4*p)
                test(len(w)*omega-(7+i)==(p-i)*delta,"block displacement")
                l,r=(0,1-p) if w==A else (1-p,1)
                start=f+l*delta+n*omega
                end=f+r*delta+n*omega
                k=start//1
                seg.append(k)
                a,b=(0,f) if sign=="+" else (f,1)
                test(a<=start-k<end-k<=b,"endpoint "+str(n))
            test(len(set(seg))==1,"inconsistent wrap")
    r=rights[2:]+rights[:2]
    for seq in ([F("0.5364"),*r,F("0.5366")],[F("1.119"),*lefts,F("1.122")]):
        test(all(x<y for x,y in zip(seq,seq[1:])),"interleaving")
    print("All 34 windows, 33 nodes, both first returns, projective separation, parity and 62 affine tests passed.")


def finite():
    # Recompute all reflectances by complex Gaussian integer interface amplitudes.
    # All indices are scaled by 2. Interface acts on the pair (X,Y) for r=X/Y.
    def interface(v,front,rear):
        a,b=front-rear,front+rear
        x,y,u,vv=v
        return b*x+a*u,b*y+a*vv,a*x+b*u,a*y+b*vv

    def reflect(v,front):
        x,y,u,vv=interface(v,2,front)
        return F(x*x+y*y,u*u+vv*vv)

    def generate(substrate):
        empty=(0,0,1,0)
        stack=[("",substrate,empty,empty)]
        while stack:
            w,last,s,l=stack.pop()
            for front,letter in [(4,"H"),(2,"L")]:
                x,y,u,v=interface(s,front,last)
                short=(-x,-y,u,v)
                x,y,u,v=interface(l,front,last)
                long=(y,-x,u,v)
                yield w+letter,min(reflect(short,front),reflect(long,front))
                if len(w)+1<16:
                    stack.append((w+letter,front,short,long))

    # Establish the direct phase-zero sign including exact hits at 0 and 7.
    bounds=tuple(map(F,II["turn"]))
    w=""
    for i in range(32):
        a,b=[i*t for t in bounds]
        test(a//1==b//1,"ambiguous wrap")
        ds=[(i*t)%1-(7*t-1) for t in bounds]
        test(max(ds)<0 or min(ds)>=0, "ambiguous cut")
        w+="H" if (ds[0]<0)==(i%2==0) else "L"
    test(w==ref["finite"]["phase_zero"], "phase zero spelling")
    for side in (2,3):
        best=[-1]*17
        ties=[set() for _ in best]
        prefix=[None]*17
        counts=[0]*17
        for word,score in generate(side):
            i=len(word)
            counts[i]+=1
            if w.startswith(word):
                prefix[i]=score
            if score>=best[i]:
                if score>best[i]:
                    best[i]=score
                    ties[i].clear()
                ties[i].add(word)
        data=ref["finite"][str(F(side,2))]
        test(len(data)==16,"lengths")
        for n,r in enumerate(data,1):
            test(counts[n]==2**n==r["count"] and n==r["n"] and best[n]==F(r["optimum"])
                 and set(r["ties"])==ties[n] and len(r["ties"])==len(ties[n])
                 and prefix[n]==F(r["prefix"]),"finite results")
        print("Substrate",F(side,2),"words",sum(counts),"all optima and ties checked",
              "prefix wins",[i for i in range(1,17) if prefix[i]==best[i]],"ties at 16",len(ties[16]))


def controls():
    for w in [C,C+E]:
        a,b,c,d=matrix(w)
        g=scalar(w,ul,vl)
        s=10**48
        y=F((s*c)//a,s)
        l=F((s*g*a)//1,s)
        r=F((s*g*b)//1,s)
        gap=32*max(abs(i*g-j) for i,j in zip((a,b,c,d),(l,r,y*l,y*r)))+F(60*64,s)
        test(gap>F(1,10**25) and (gap>F(1,10**19))==(w==C),"anchor controls")
        print("Original anchor",len(w),"error charge %.12g"%float(gap))
    # Deliberately keep failed parameter choices. These are overlapping trials.
    for anchor,d,expected in [(A,13,8),(B,13,9),(A+B,13,9),(C,13,9),(A+B,20,9),
                              (A+B,28,13),(A+B,32,13),(C,32,13)]:
        norms=alternate(anchor,d)
        test(sum(norms[w]<1 for w in forbid)==expected,"alternate count")
        if anchor==A+B and d==28:
            test(max(norms[w] for w in forbid)<F("0.999819"),"alternate margin")
            test(min(norms[w] for w in mixed)>=1,"mixed controls")
            for w in forbid+mixed:
                print("  word",w,"upper estimate %.12f"%float(norms[w]))


if __name__=="__main__":
    trial1()
    combinatorics(*trial2())
    controls()
    finite()
    print("Arithmetic checks passed. Display decimals are diagnostic only.")
