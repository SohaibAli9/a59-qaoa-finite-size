"""NON-CERTIFYING 80-digit diagnostic. Requires mpmath; never used by verifier."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import mpmath as m
import json,csv,time
from math import comb
from pathlib import Path
m.mp.dps=80
ROOT=Path(__file__).resolve().parents[1]

def optimizer(q):
 def f(t):
  a=m.exp(-t/2);u=1/(q*t);v=m.sqrt(u/(1-u));th=m.atan(a*v)
  return m.tan((q-1)*th)-a/v
 # Follow the known principal stationary branch from the q=3 seed.
 seed=m.mpf('1.1098675392030472689') if q==3 else optimizer.previous
 t=m.findroot(f,(seed,seed+m.mpf('.03')),tol=m.mpf('1e-75'))
 optimizer.previous=t
 u=1/(q*t);a=m.exp(-t/2);s=m.sqrt(u);c=m.sqrt(1-u);th=m.atan(a*s/c)
 assert 0<th<m.pi/(2*q) and abs(f(t))<m.mpf('1e-70')
 return t,m.sqrt(t)/2,m.asin(s)/2,c,s

def finite(q,n,t,g,coeff):
 p=[1]+[0]*q
 for _ in range(q):p=[((n-j+1)*p[j-1] if j else 0)+((j+1)*p[j+1] if j<q else 0) for j in range(q+1)]
 assert sum(p)==n**q and min(p)>=0
 v=m.mpf(0)
 for d in range(1,min(n,q)+1,2):
  B=sum(p[j]*coeff[j][d] for j in range(d,min(n,q)+1))
  E=m.exp(-m.mpf(n)*t/(4*q)*(1-(1-m.mpf(2*d)/n)**q))
  v+=B*E
 return 2*g*v/(q*n**q)

def main():
 start=time.monotonic();summary=[]
 with (ROOT/'data/diagnostic_scan.csv').open('w') as f:
  out=csv.writer(f);out.writerow(['q','n','nu_finite','nu_limit','ratio','status'])
  for q in range(3,41):
   t,g,b,c,s=optimizer(q);a=m.exp(-t/2)
   lim=-2*g/q*m.im((c-1j*a*s)**q)
   coeff=[[m.mpf(0)]*(q+1) for _ in range(q+1)]
   for j in range(q+1):
    for d in range(1,j+1,2):coeff[j][d]=(-1)**((d-1)//2)*comb(j,d)*c**(j-d)*s**d
   ratios=[]
   for n in range(1,201):
    v=finite(q,n,t,g,coeff);ratio=v/lim;ratios.append(ratio)
    out.writerow([q,n,m.nstr(v,75),m.nstr(lim,75),m.nstr(ratio,75),'diagnostic only'])
   summary.append({'q':q,'t':m.nstr(t,75),'gamma':m.nstr(g,75),'beta':m.nstr(b,75),'limit':m.nstr(lim,75),'max_ratio':m.nstr(max(ratios),75),'argmax_n':1+ratios.index(max(ratios)),'violations':sum(r>=1 for r in ratios)})
   print('diagnostic q=%d max_ratio=%s n=%d'%(q,m.nstr(max(ratios),12),1+ratios.index(max(ratios))),flush=True)
 (ROOT/'data/diagnostic_summary.json').write_text(json.dumps({'status':'Uncertified high precision diagnostic, not a proof','dps':80,'n_range':[1,200],'q_range':[3,40],'seconds':time.monotonic()-start,'results':summary},indent=2)+'\n')
if __name__=='__main__':main()
