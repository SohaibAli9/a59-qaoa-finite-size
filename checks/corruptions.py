"""Systematic malicious certificate controls; all proof bounds are recomputed."""
import copy,json,random
from fractions import Fraction as Q
from pathlib import Path
from rational import I
import certify,higher
ROOT=Path(__file__).resolve().parents[1]

def controls():
 count=0
 for module,filename in ((certify,'certificate.json'),(higher,'higher_certificate.json')):
  original=json.loads((ROOT/'data'/filename).read_text())
  def reject(cert):
   nonlocal count
   try:module.verify(cert,True)
   except (AssertionError,ValueError,TypeError,KeyError):count+=1
   else:raise AssertionError('malicious certificate accepted')
  for qs,c in original['cases'].items():
   q=int(qs);t=I(*map(Q,c['t']))
   for field in ('small_n','cover'):
    for i,r in enumerate(c[field]):
     bad=copy.deepcopy(original)
     v=(module.direct(q,t,r['n'] if module is higher else I(Q(1,r['n']))) if field=='small_n' else module.quotient(q,t,I(*map(Q,r['w']))))
     bad['cases'][qs][field][i]['lower']=str(v.lo+Q(1,10**40));reject(bad)
     bad=copy.deepcopy(original);bad['cases'][qs][field].pop(i);reject(bad)
   for sign in (-1,1):
    bad=copy.deepcopy(original);bad['cases'][qs]['t']=[str(Q(v)+sign*Q(1,10**45)) for v in c['t']];reject(bad)
    for angle in ('gamma','beta'):
     bad=copy.deepcopy(original);bad['cases'][qs]['angles'][angle]=[str(Q(v)+sign*Q(1,10**45)) for v in c['angles'][angle]];reject(bad)
   bad=copy.deepcopy(original);bad['cases'][qs]['cover'][0]['w'][0]='1/1000000000000';reject(bad)
   bad=copy.deepcopy(original);bad['cases'][qs]['cover'][-1]['w'][1]=str(Q(1,q)-Q(1,10**12));reject(bad)
   bad=copy.deepcopy(original);bad['cases'][str(q+100)]=bad['cases'].pop(qs);reject(bad)
  # Seeded random overclaims at random entries, in addition to every-row tests.
  rng=random.Random(5902)
  for _ in range(120):
   bad=copy.deepcopy(original);qs=rng.choice(list(bad['cases']));field=rng.choice(('cover','small_n'));row=rng.choice(bad['cases'][qs][field]);row['lower']=str(10**rng.randrange(6,12));reject(bad)
 print('PASS: %d targeted and seeded malicious certificates rejected'%count)
 return count
if __name__=='__main__':controls()
