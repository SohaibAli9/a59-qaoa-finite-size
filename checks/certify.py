"""Exact rational certificate verifier for the all-n q=3 and q=4 results."""
import argparse,copy,json
from pathlib import Path
from fractions import Fraction as Q
from rational import I,exp,phi,horner
import angles
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[1]

def parameters(q,t):
    assert q in (3,4)
    z=3*(t-1) if q==3 else (4*t-1)*(t-1)/(3*t-1)
    return z,1/(q*t)

def root_function(q,t):
    z,_=parameters(q,t)
    return z-exp(-t)

def pieces(q,t):
    z,u=parameters(q,t)
    if q==3:
        P=[I(1),I(-3),I(2)]
        A=[3*(1-u),3-9*(1-u),-2+6*(1-u)]
        x=[t,-Q(2,3)*t]; y=[9*t,-18*t]
    else:
        P=[I(1),I(-6),I(11),I(-6)]
        A=[1-u,3-6*(1-u),-7+11*(1-u),4-6*(1-u)]
        x=[Q(3,2)*t,-2*t,t]; y=[Q(27,2)*t,-54*t,81*t]
    return z,u,P,A,x,y

def quotient(q,t,w):
    return _quotient(q,t.lo,t.hi,w.lo,w.hi)

@lru_cache(maxsize=8192)
def _quotient(q,lo,hi,wa,wb):
    t=I(lo,hi);w=I(wa,wb)
    """Exact symbolic cancellation of F(0)=0 BEFORE interval evaluation."""
    z,u,P,A,x,y=pieces(q,t)
    Av=horner(A,w); Pv=horner(P,w)
    X=horner(x,w); Y=horner(y,w)
    return (-horner(A[1:],w)+u*z*horner(P[1:],w)
            -Av*X*phi(w*X)+u*z*Pv*Y*phi(w*Y))

def direct(q,t,w):
    return _direct(q,t.lo,t.hi,w.lo,w.hi)

@lru_cache(maxsize=8192)
def _direct(q,lo,hi,wa,wb):
    t=I(lo,hi);w=I(wa,wb)
    z,u,P,A,x,y=pieces(q,t)
    L=I(2) if q==3 else 1-(1+z)*u
    pv=horner(P,w)
    extra=I(0) if pv.lo==pv.hi==0 else u*z*pv*exp(w*horner(y,w))
    return L-horner(A,w)*exp(w*horner(x,w))+extra

@lru_cache(maxsize=256)
def optimizer_check(q,lo,hi,gamma,beta):
    assert 1<lo<hi<Q(3,2) and hi-lo<=Q(1,10**55)
    angles.verify(q,lo,hi,{'gamma':gamma,'beta':beta})
    assert root_function(q,I(lo)).hi<0 and root_function(q,I(hi)).lo>0
    t=I(lo,hi);z,u=parameters(q,t)
    assert z.lo>0 and z.hi<1 and u.lo>0 and u.hi<Q(1,2)
    assert (4*q*q*z*u-9*(1-u)).hi<0

def verify(cert,quiet=False):
    assert cert['schema']=='A59-rational-v1'
    assert {int(k) for k in cert['cases']}=={3,4}
    for qs,c in cert['cases'].items():
        q=int(qs); lo,hi=map(Q,c['t'])
        optimizer_check(q,lo,hi,tuple(c['angles']['gamma']),tuple(c['angles']['beta']))
        t=I(lo,hi)
        assert len(c['small_n'])==q-1
        for row,n in zip(c['small_n'],range(1,q)):
            assert row['n']==n
            v=direct(q,t,I(Q(1,n))); claim=Q(row['lower'])
            assert 0<claim<=v.lo, 'small-n bound'
        end=Q(0); weakest=None
        for row in c['cover']:
            a,b=map(Q,row['w']); assert a==end and a<b<=Q(1,q), 'cover gap'
            v=quotient(q,t,I(a,b)); claim=Q(row['lower'])
            assert 0<claim<=v.lo, 'quotient bound'
            weakest=claim if weakest is None else min(weakest,claim); end=b
        assert end==Q(1,q), 'cover endpoint'
        if not quiet: print(f'q={q}: root signs, {q-1} small n, {len(c["cover"])} boxes incl. w=0; F/w >= {weakest}')
    return True

def generate():
    # Exact bisection uses only rational enclosures of exp.
    cert={'schema':'A59-rational-v1','arithmetic':'Fraction; outward dyadic rounding at 320 bits','cases':{}}
    for q in (3,4):
        lo,hi=Q(1),Q(3,2)
        for _ in range(195):
            mid=(lo+hi)/2; v=root_function(q,I(mid))
            if v.hi<0: lo=mid
            elif v.lo>0: hi=mid
            else: raise AssertionError('increase precision')
        t=I(lo,hi); c={'t':[str(lo),str(hi)],'angles':angles.make(q,lo,hi),'small_n':[],'cover':[]}
        for n in range(1,q):
            v=direct(q,t,I(Q(1,n))); assert v.lo>0
            claim=Q((v.lo*10**6).__floor__(),10**6)
            c['small_n'].append({'n':n,'lower':str(claim)})
        def split(a,b):
            v=quotient(q,t,I(a,b))
            if v.lo>Q(1,1000):
                c['cover'].append({'w':[str(a),str(b)],'lower':str(Q((v.lo*10**6).__floor__(),10**6))})
            else:
                assert b-a>Q(1,2**18)
                m=(a+b)/2; split(a,m); split(m,b)
        split(Q(0),Q(1,q));cert['cases'][str(q)]=c
    verify(cert)
    (ROOT/'data/certificate.json').write_text(json.dumps(cert,indent=2)+'\n')

def negative_controls(cert):
    bad=copy.deepcopy(cert); bad['cases']['3']['t']=['11/10','110000000000000000000000000000000000000000000000000000000001/100000000000000000000000000000000000000000000000000000000000']
    bad2=copy.deepcopy(cert); bad2['cases']['4']['cover'][0]['lower']='1000'
    bad3=copy.deepcopy(cert);bad3['cases']['3']['cover'].pop(0)
    for name,c in [('wrong optimizer',bad),('false bound',bad2),('missing w=0 box',bad3)]:
        try: verify(c,True)
        except AssertionError: print('Negative control rejected:',name)
        else: raise AssertionError('accepted corruption: '+name)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');p.add_argument('--certificate',default=str(ROOT/'data/certificate.json')); args=p.parse_args()
    if args.generate:generate()
    else:
        cert=json.loads(Path(args.certificate).read_text());verify(cert);negative_controls(cert)
        print('PASS: exact rational certificates and all negative controls')
