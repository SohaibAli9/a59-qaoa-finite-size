"""Exact rational angle boxes derived from the certified t bracket."""
from functools import lru_cache
from fractions import Fraction as Q
from math import isqrt
from rational import I
from replay import trig

def make(q,lo,hi):
 scale=2**200
 def floor_root(x):return Q(isqrt((x.numerator*scale*scale)//x.denominator),scale)
 gl=floor_root(lo/4);gh=floor_root(hi/4)+Q(1,scale)
 u=I(1)/(q*I(lo,hi));bl,bh=Q(0),Q(1,2)
 for _ in range(195):
  mid=(bl+bh)/2;s2=trig(2*mid)**2
  if s2.hi<u.lo:bl=mid
  elif s2.lo>u.hi:bh=mid
  else:break
 return {'gamma':[str(gl),str(gh)],'beta':[str(bl),str(bh)]}

def verify(q,lo,hi,boxes):
 return _verify(q,lo,hi,tuple(boxes["gamma"]),tuple(boxes["beta"]))

@lru_cache(maxsize=512)
def _verify(q,lo,hi,gamma,beta):
 boxes={"gamma":gamma,"beta":beta}
 gl,gh=map(Q,boxes['gamma']);bl,bh=map(Q,boxes['beta'])
 assert 0<gl<gh and gh-gl<Q(1,10**55)
 assert 4*gl*gl<=lo and 4*gh*gh>=hi
 assert 0<bl<bh<Q(1,2) and bh-bl<Q(1,10**55)
 u=I(1)/(q*I(lo,hi))
 assert (trig(2*bl)**2).hi<u.lo
 assert (trig(2*bh)**2).lo>u.hi
