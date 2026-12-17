"""Independent exact interval Gaussian sums (q=2..12, n=2..5) and ordered-tuple occupancy replay."""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import product
from math import comb,factorial
from rational import I,exp

class C:
    def __init__(self,r=0,i=0):
        if isinstance(r,C):self.r,self.i=r.r,r.i
        else:self.r,self.i=I(r),I(i)
    def __add__(self,b):b=C(b);return C(self.r+b.r,self.i+b.i)
    __radd__=__add__
    def __neg__(self):return C(-self.r,-self.i)
    def __sub__(self,b):return self+-C(b)
    def __mul__(self,b):
        b=C(b);return C(self.r*b.r-self.i*b.i,self.r*b.i+self.i*b.r)
    __rmul__=__mul__
    def __pow__(self,n):
        v=C(1)
        for _ in range(n):v=v*self
        return v
    def conj(self):return C(self.r,-self.i)

@lru_cache(maxsize=8192)
def trig(x,cos=False):
    x=Q(x); assert abs(x)<1
    # Absolute tail after degree 100 is bounded by geometric majorant.
    start=0 if cos else 1
    terms=[(-1)**k*x**(2*k+start)/factorial(2*k+start) for k in range(50)]
    m=100+start;err=abs(x)**m/factorial(m)/(1-abs(x)/Q(m+1))
    return I(sum(terms)-err,sum(terms)+err)

def occupancy(q,n):
    p=[Q(1)]+[Q(0)]*q; w=Q(1,n)
    for _ in range(q):
        p=[((1-(j-1)*w)*p[j-1] if j else 0)+((j+1)*w*p[j+1] if j<q else 0) for j in range(q+1)]
    assert sum(p)==1 and min(p)>=0
    assert all(p[j]==0 for j in range(n+1,q+1))
    return p

def finite(q,n,g,b):
    c,s=trig(2*b,True),trig(2*b);p=occupancy(q,n);v=C()
    for j in range(min(q,n)+1):
        for d in range(j+1):
            E=exp(-g*g*Q(n,q)*(1-(1-Q(2*d,n))**q))
            v+=p[j]*comb(j,d)*C(c)**(j-d)*C(0,-s)**d*C(E)
    return -Q(2,q)*g*v.i

def gaussian(q,n,g,b):
    xs=list(product((-1,1),repeat=n)); c,s=trig(b,True),trig(b)
    amps=[C(c)**(n-x.count(-1))*C(0,-s)**x.count(-1) for x in xs]
    K=lambda x,y:Q(n,q)*Q(sum(a*b for a,b in zip(x,y)),n)**q
    z=(1,)*n;v=C()
    for i,x in enumerate(xs):
        for j,y in enumerate(xs):
            v+=amps[i]*amps[j].conj()*C(0,g*(K(z,y)-K(z,x)))*C(exp(-g*g*(Q(n,q)-K(x,y))))
    assert v.i.lo<=0<=v.i.hi, "Gaussian sum must be real"
    return v.r/Q(n)

GAUSSIAN_Q=tuple(range(2,13))
GAUSSIAN_N=(2,3,4,5)

def compositions(q,n):
    """All occupancy vectors (k_1,...,k_n) with sum q."""
    if n==1:
        yield (q,);return
    for k in range(q+1):
        for rest in compositions(q-k,n-1):yield (k,)+rest

def multinomial_parity_histogram(q,n):
    """Odd-bin counts by multinomial weights: independent of the recurrence."""
    hist=[0]*(q+1)
    for ks in compositions(q,n):
        m=factorial(q)
        for k in ks:m//=factorial(k)
        hist[sum(k%2 for k in ks)]+=m
    assert sum(hist)==n**q
    return [Q(h,n**q) for h in hist]

def main():
    g,b=Q(47,100),Q(31,100);cases=0
    for n in GAUSSIAN_N:
        for q in GAUSSIAN_Q:
            v=finite(q,n,g,b);u=gaussian(q,n,g,b);d=v-u
            assert d.lo<=0<=d.hi
            assert max(abs(d.lo),abs(d.hi))<Q(1,10**65)
            cases+=1
        print(f'n={n}: q={GAUSSIAN_Q[0]}..{GAUSSIAN_Q[-1]} exact Gaussian-vs-occupancy differences enclosed in (-10^-65,10^-65)')
    # q=2 algebra: P_22=1-w; Im M_2=-2cs E_1;
    # E_1=exp(-2g^2)*exp(2g^2/n), so the exact factor follows.
    limit=g*exp(-2*g*g)*(2*trig(2*b)*trig(2*b,True))
    for n in (1,2,3,4,10,100):
        a=finite(2,n,g,b);f=limit*(1-Q(1,n))*exp(2*g*g/Q(n));d=a-f
        assert d.lo<=0<=d.hi and max(abs(d.lo),abs(d.hi))<Q(1,10**65)
    # Independent tuple parity counts catch normalization errors:
    # brute-force enumeration of every ordered tuple where n^q is small,
    # and multinomial counting over occupancy vectors for every tested (q,n).
    brute=0
    for n in GAUSSIAN_N:
        for q in GAUSSIAN_Q:
            assert multinomial_parity_histogram(q,n)==occupancy(q,n)
            if n**q<=10**5:
                hist=[0]*(q+1)
                for tup in product(range(n),repeat=q):
                    j=sum(tup.count(k)%2 for k in range(n)); hist[j]+=1
                assert [Q(h,n**q) for h in hist]==occupancy(q,n)
                brute+=1
    print(f'PASS: {cases} exact 65-digit Gaussian-sum replays (q=2..12, n=2..5), q=2 factor at 6 sizes, '
          f'occupancy law checked by multinomial counting at {cases} sizes and by brute-force tuple enumeration at {brute}')
    return cases
if __name__=='__main__':main()
