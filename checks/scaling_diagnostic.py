"""Uncertified high precision regime diagnostic, independent of proof replay."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2'; os.environ['OMP_NUM_THREADS']='2'
import mpmath as m
from math import comb
from pathlib import Path
import json,time
from diagnostic import optimizer, finite
m.mp.dps=80
rows=[];start=time.monotonic()
for q in range(3,101):
 t,g,b,c,s=optimizer(q)
 if q not in (10,20,40,60,100):continue
 a=m.exp(-t/2);V=-2*g/q*m.im((c-1j*a*s)**q)
 coeff=[[m.mpf(0)]*(q+1) for _ in range(q+1)]
 for j in range(q+1):
  for d in range(1,j+1,2):coeff[j][d]=(-1)**((d-1)//2)*comb(j,d)*c**(j-d)*s**d
 D=1-s*s+a*a*s*s
 c1=(q-1)/(2*D)*(1-(q+1)*s*s-(q-1)*a*a*(1-s*s))
 for n in sorted(set((1,q,q*q//10,q*q//2,q*q,2*q*q,5*q*q,q**3))):
  p=[1]+[0]*q
  for _ in range(q):p=[((n-j+1)*p[j-1] if j else 0)+((j+1)*p[j+1] if j<q else 0) for j in range(q+1)]
  def md(j):
   return sum(comb(j,d)*c**(j-d)*(-1j*s)**d*m.exp(-n*t/(4*q)*(1-(1-m.mpf(2*d)/n)**q)) for d in range(j+1))
  er={str(d):m.nstr(m.exp(-m.mpf(n)*t/(4*q)*(1-(1-m.mpf(2*d)/n)**q)+t*d/2),30) for d in (1,2,3) if d<=n}
  r={'q':q,'n':n,'t':m.nstr(t,40),'ratio':m.nstr(finite(q,n,t,g,coeff)/V,40),'c1_over_V':m.nstr(c1,40),'odd_support_probabilities':[m.nstr(m.mpf(p[q-2*k])/n**q,30) for k in range(min(q//2+1,5))],'exp_correction':er,'Mq_im_ratio':m.nstr(m.im(md(q))/m.im((c-1j*a*s)**q),30) if n>=q else None,'qa_s':m.nstr(q*a*s,30),'Mq_abs_ratio':m.nstr(abs(md(q))/abs((c-1j*a*s)**q),30) if n>=q else None,'Mq_minus2_im_ratio':m.nstr(m.im(md(q-2))/m.im((c-1j*a*s)**q),30) if n>=q else None}
  rows.append(r)
 print(q,'t=',m.nstr(t,10),'c1/V=',m.nstr(c1,10),'ratio at q^2=',next(r['ratio'] for r in rows if r['q']==q and r['n']==q*q),flush=True)
Path(__file__).resolve().parents[1].joinpath('data/scaling_diagnostic.json').write_text(json.dumps({'status':'Uncertified, not proof input','dps':80,'seconds':time.monotonic()-start,'rows':rows},indent=2)+'\n')
