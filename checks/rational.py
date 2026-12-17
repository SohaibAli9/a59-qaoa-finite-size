"""Outward-rounded rational interval arithmetic; no third-party dependencies."""
if not __debug__:
    raise RuntimeError("Run without -O: assertions enforce certificate obligations")
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
BITS = 320
DEN = 1 << BITS

def down(x): return Q((x.numerator * DEN) // x.denominator, DEN)
def up(x): return -down(-x)
class I:
    def __init__(self, lo, hi=None):
        if isinstance(lo,I):
            assert hi is None, "interval copy does not accept a second endpoint"
            self.lo,self.hi=lo.lo,lo.hi; return
        self.lo=Q(lo); self.hi=Q(lo if hi is None else hi)
        assert self.lo <= self.hi
    def __add__(self,b):
        b=I(b); return I(down(self.lo+b.lo),up(self.hi+b.hi))
    __radd__=__add__
    def __neg__(self): return I(-self.hi,-self.lo)
    def __sub__(self,b): return self+-I(b)
    def __rsub__(self,b): return I(b)+-self
    def __mul__(self,b):
        b=I(b); a=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        return I(down(min(a)),up(max(a)))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=I(b); assert b.lo*b.hi>0, 'division through zero'
        return self*I(down(1/b.hi),up(1/b.lo))
    def __rtruediv__(self,b): return I(b)/self
    def __pow__(self,n):
        assert isinstance(n,int) and n>=0
        if n==0:return I(1)
        if n%2==0 and self.lo<=0<=self.hi:
            return I(0,up(max(abs(self.lo),abs(self.hi))**n))
        return I(down(min(self.lo**n,self.hi**n)),up(max(self.lo**n,self.hi**n)))

def _small_phi(x,degree=100):
    M=max(abs(x.lo),abs(x.hi)); assert M<=Q(1,2)
    p=I(Q(1,factorial(degree)))
    for k in range(degree-2,-1,-1): p=p*x+Q(1,factorial(k+1))
    err=M**degree/factorial(degree+1)/(1-M/Q(degree+2))
    return p+I(-up(err),up(err))

@lru_cache(maxsize=8192)
def _exp_point(x,degree):
    k=0
    while abs(x)>Q(1,2): x/=2; k+=1
    y=I(x); e=1+y*_small_phi(y,degree)
    for _ in range(k): e=e**2
    return e

def exp(x,degree=100):
    """Monotone endpoint evaluation, exact reduction and outward squaring."""
    x=I(x)
    lo=_exp_point(x.lo,degree)
    hi=lo if x.lo==x.hi else _exp_point(x.hi,degree)
    return I(lo.lo,hi.hi)

def phi(x,degree=100):
    """Integral_0^1 exp(tx) dt is increasing. Reduction avoids division at 0.
    phi(2y)=phi(y)*(1+exp(y))/2.
    """
    x=I(x)
    def point(v):
        k=0
        while abs(v)>Q(1,2): v/=2;k+=1
        y=I(v); p=_small_phi(y,max(degree,100)); e=1+y*p
        for _ in range(k): p=p*(1+e)/2;e=e**2
        return p
    lo=point(x.lo);hi=lo if x.lo==x.hi else point(x.hi)
    return I(lo.lo,hi.hi)

def horner(coeff,x):
    r=I(0)
    for c in reversed(coeff):r=r*x+c
    return r
