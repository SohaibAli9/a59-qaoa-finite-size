"""General occupancy polynomial certificates, instantiated at q=5,...,20."""
from fractions import Fraction as Q
from math import comb
import json,copy
from pathlib import Path
from rational import I,exp,phi,horner
import angles
from functools import lru_cache
from centered import evaluate
QS=tuple(range(5,21))
ROOT=Path(__file__).resolve().parents[1]

def padd(a,b):
 c=[Q(0)]*max(len(a),len(b))
 for i,v in enumerate(a):c[i]+=v
 for i,v in enumerate(b):c[i]+=v
 return c

def mul_linear(a,x,y):return padd([x*v for v in a],[Q(0)]+[y*v for v in a])
@lru_cache(maxsize=64)
def occupancy_polynomials(q):
 p=[[Q(1)]]+[[Q(0)] for _ in range(q)]
 for _ in range(q):
  p=[padd(mul_linear(p[j-1],1,-(j-1)) if j else [Q(0)],mul_linear(p[j+1],0,j+1) if j<q else [Q(0)]) for j in range(q+1)]
 return p

def H(q,u,z):
 """Thermodynamic polynomial after factoring a*s*(c for even q)."""
 r=(q-1)//2
 return sum((-1)**k*comb(q,2*k+1)*((1-u)**(r-k))*(u*z)**k for k in range(r+1))
def D(q,u,z):
 r=(q-1)//2; h=H(q,u,z); dh=I(0)
 for k in range(r+1):
  fac=(-1)**k*comb(q,2*k+1)*z**k
  if k:dh+=fac*k*u**(k-1)*(1-u)**(r-k)
  if r>k:dh-=fac*(r-k)*u**k*(1-u)**(r-k-1)
 return h+2*u*dh if q%2 else (1-2*u)*h+2*u*(1-u)*dh

def root(q,t):return D(q,1/(q*t),exp(-t))
@lru_cache(maxsize=32)
def cached_terms(q,lo,hi):
 t=I(lo,hi)
 z=exp(-t); u=1/(q*t);p=occupancy_polynomials(q);out=[]
 for d in range(1,q+1,2):
  b=[I(0)]*(q+1)
  for j in range(d,q+1):
   if j%2!=q%2:continue
   fac=(-1)**((d-1)//2)*comb(j,d)*(1-u)**((j-d)//2)*(u*z)**((d-1)//2)
   for k,v in enumerate(p[j]):b[k]+=v*fac
  # f_d(w) = t/(4q) sum_{k=2}^q (-1)^k C(q,k)(2d)^k w^(k-1)
  x=[t*Q((-1)**k*comb(q,k)*(2*d)**k,4*q) for k in range(2,q+1)]
  out.append((b,x))
 return out

def quotient(q,t,w):
    return _quotient(q,t.lo,t.hi,w.lo,w.hi)

@lru_cache(maxsize=8192)
def _quotient(q,lo,hi,wa,wb):
 t=I(lo,hi);w=I(wa,wb)
 return -sum(evaluate(b[1:],w)+evaluate(b,w)*evaluate(x,w)*phi(evaluate([I(0)]+x,w)) for b,x in cached_terms(q,t.lo,t.hi))
def direct(q,t,n):
 return _direct(q,t.lo,t.hi,n)

@lru_cache(maxsize=8192)
def _direct(q,lo,hi,n):
 t=I(lo,hi)
 w=Q(1,n);u=1/(q*t);z=exp(-t);p=occupancy_polynomials(q)
 v=H(q,u,z)
 for j in range(q%2,min(n,q)+1,2):
  pj=sum(c*w**k for k,c in enumerate(p[j]))
  if pj==0:continue
  for d in range(1,j+1,2):
   fac=(-1)**((d-1)//2)*comb(j,d)*(1-u)**((j-d)//2)*(u*z)**((d-1)//2)
   x=t*(Q(d,2)-Q(n,4*q)*(1-(1-Q(2*d,n))**q))
   v-=pj*fac*exp(x)
 return v

@lru_cache(maxsize=256)
def optimizer_check(q,a,b,gamma,beta):
 assert 1<a<b<q and b-a<Q(1,10**55)
 angles.verify(q,a,b,{'gamma':gamma,'beta':beta})
 assert root(q,I(a)).hi<0 and root(q,I(b)).lo>0
 t=I(a,b);u=1/(q*t);z=exp(-t)
 assert (4*q*q*z*u-9*(1-u)).hi<0
 assert H(q,u,z).lo>0

def verify(cert,quiet=False):
 assert cert['schema']=='A59-higher-v1'; assert set(cert['cases'])==set(map(str,QS))
 for qs,c in cert['cases'].items():
  q=int(qs);a,b=map(Q,c['t'])
  optimizer_check(q,a,b,tuple(c['angles']['gamma']),tuple(c['angles']['beta']))
  t=I(a,b)
  assert [r['n'] for r in c['small_n']]==list(range(1,q))
  for r in c['small_n']:
   assert 0<Q(r['lower'])<=direct(q,t,r['n']).lo
  end=Q(0)
  for r in c['cover']:
   a,b=map(Q,r['w']);assert a==end and a<b<=Q(1,q)
   assert 0<Q(r['lower'])<=quotient(q,t,I(a,b)).lo
   end=b
  assert end==Q(1,q)
  if not quiet:print('q=%d: global optimizer bracket, %d small n, %d rational boxes incl. w=0; min claimed F/w=%s'%(q,q-1,len(c['cover']),min(Q(r['lower']) for r in c['cover'])))
 return True

def generate():
 cert={'schema':'A59-higher-v1','cases':{}}
 for q in QS:
  lo,hi=Q(1),Q(q)
  assert root(q,I(lo)).hi<0 and root(q,I(hi)).lo>0
  for _ in range(195):
   m=(lo+hi)/2;v=root(q,I(m))
   if v.hi<0:lo=m
   elif v.lo>0:hi=m
   else:raise AssertionError('precision')
  t=I(lo,hi);c={'t':[str(lo),str(hi)],'angles':angles.make(q,lo,hi),'small_n':[],'cover':[]}
  for n in range(1,q):
   v=direct(q,t,n);assert v.lo>0,(q,n,float(v.lo))
   c['small_n'].append({'n':n,'lower':str(Q((v.lo*10**6).__floor__(),10**6))})
  def split(a,b):
   v=quotient(q,t,I(a,b))
   if v.lo>Q(1,1000):c['cover'].append({'w':[str(a),str(b)],'lower':str(Q((v.lo*10**6).__floor__(),10**6))})
   else:
    assert b-a>Q(1,2**24),(q,a,b,float(v.lo))
    m=(a+b)/2;split(a,m);split(m,b)
  split(Q(0),Q(1,q));cert['cases'][str(q)]=c
  print('Generated q=%d: %d boxes'%(q,len(c['cover'])),flush=True)
 verify(cert);(ROOT/'data/higher_certificate.json').write_text(json.dumps(cert,indent=2)+'\n')
if __name__=='__main__':
 import sys
 if '--generate' in sys.argv:generate()
 else:
  c=json.loads((ROOT/'data/higher_certificate.json').read_text());verify(c)
  c=copy.deepcopy(c);c['cases']['6']['cover'][0]['lower']='1000'
  try:verify(c,True)
  except AssertionError:print('Negative control rejected: corrupted q=6 bound')
  else:raise AssertionError('corruption accepted')
