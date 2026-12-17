"""Two exact transfer calculations for lossless stacks, all words substrate first."""
from dataclasses import dataclass
from fractions import Fraction as F


@dataclass(frozen=True)
class Media:
    low: F
    high: F
    incident: F
    substrate: F

    def __post_init__(self):
        vals = (self.low,self.high,self.incident,self.substrate)
        if any(not isinstance(x,(int,F)) or x<=0 for x in vals) or self.high <= self.low:
            raise ValueError("use positive rational indices with H>L")

    def index(self, symbol):
        if symbol == "H":
            return F(self.high)
        if symbol == "L":
            return F(self.low)
        raise ValueError("unknown layer")


# Idealized, exact, nondispersive index pairs. Same materials, two terminations.
MATCHED = Media(F(36,25), F(9,4), F(9,5), F(9,5))
ASYMMETRIC = Media(F(36,25), F(9,4), F(1), F(3,2))
IDENTITY = (1,0,0,1)


def layer(n, long):
    p,q = n.numerator, n.denominator
    diag = p*q if long else 0
    return diag,q*q,-p*p,diag


def product(m,n):
    a,b,c,d = m
    e,f,g,h = n
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def ports(media):
    p,q = media.incident.numerator,media.incident.denominator
    u,v = media.substrate.numerator,media.substrate.denominator
    return p*v, q*u, p*u, q*v


def power(m,terms):
    """Integer numerator R, numerator T and shared denominator."""
    a,b,c,d = m
    i,j,k,l = terms
    den = (i*a+j*d)**2+(k*b-l*c)**2
    nr = (i*a-j*d)**2+(k*b+l*c)**2
    nt = 4*i*j*(a*d-b*c)
    if nr+nt != den or nt <= 0:
        raise ArithmeticError("power conservation or determinant failure")
    return nr,nt,den


def response(word, media=MATCHED, long=False):
    m = IDENTITY
    for symbol in word:
        m = product(layer(media.index(symbol),long),m)
    nr,nt,den = power(m,ports(media))
    return F(nr,den), F(nt,den)


def fresnel(word, media=MATCHED, long=False):
    """Independent interface recursion with exact Gaussian rational amplitudes.

    Propagate reflected amplitude and transmitted intensity separately.
    The phase -i at the longer wavelength is the round-trip phase.
    """
    x,y,trans = F(0),F(0),F(1)
    rear = F(media.substrate)
    for i, symbol in enumerate(word+"!"):
        n = F(media.incident) if i==len(word) else media.index(symbol)
        f = (n-rear)/(n+rear)
        a,b = 1+f*x, f*y
        den = a*a+b*b
        trans *= (1+f)**2/den
        x,y = ((f+x)*a+y*b)/den, (y*a-(f+x)*b)/den
        if i<len(word):
            x,y = (y,-x) if long else (-x,-y)
        rear = n
    R,T = x*x+y*y,trans*media.substrate/media.incident
    if R+T != 1:
        raise ArithmeticError("Fresnel recursion violated energy conservation")
    return R,T


def score(word, media=MATCHED):
    return min(response(word,media,False)[0],response(word,media,True)[0])


def exhaustive(limit, media=MATCHED):
    """Visit each nonempty word to 'limit' once. No symmetry or float pruning."""
    if not isinstance(limit,int) or limit<1:
        raise ValueError("positive integer length required")
    channels = [(ch,layer(media.index(ch),False),layer(media.index(ch),True)) for ch in "HL"]
    bc = ports(media)
    best = [[-1,1,[],0] for i in range(limit+1)]

    def visit(n,short,long,word):
        for ch,us,ul in channels:
            A,B = product(us,short),product(ul,long)
            r1,_,d1 = power(A,bc)
            r2,_,d2 = power(B,bc)
            p,q = (r1,d1) if r1*d2 <= r2*d1 else (r2,d2)
            state = best[n]
            state[3] += 1
            gap = p*state[1]-q*state[0]
            new_word = word+ch
            if gap>0:
                state[:3] = [p,q,[new_word]]
            elif gap==0:
                state[2].append(new_word)
            if n<limit:
                visit(n+1,A,B,new_word)

    visit(1,IDENTITY,IDENTITY,"")
    for n,(p,q,words,count) in enumerate(best[1:],1):
        if count != 2**n:
            raise ArithmeticError("missing words")
        yield n, F(p,q), words, count
