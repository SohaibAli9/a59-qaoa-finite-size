"""Taylor-centered polynomial enclosure, with exact coefficient translation."""
from fractions import Fraction as Q
from math import comb
from rational import I,down,up

def evaluate(coeff,w):
    m=(w.lo+w.hi)/2;h=(w.hi-w.lo)/2
    assert m>=0
    powers=[m**j for j in range(len(coeff))]
    low=high=Q(0)
    for k in range(len(coeff)):
        weights=[comb(j,k)*powers[j-k] for j in range(k,len(coeff))]
        lo=sum(coeff[j].lo*weights[j-k] for j in range(k,len(coeff)))
        hi=sum(coeff[j].hi*weights[j-k] for j in range(k,len(coeff)))
        if k==0:low+=lo;high+=hi
        elif k%2:
            r=max(abs(lo),abs(hi))*h**k;low-=r;high+=r
        else:
            low+=min(0,lo)*h**k;high+=max(0,hi)*h**k
    return I(down(low),up(high))
