"""Independent exact-series tests of reduced exponentials and proof constants."""
from fractions import Fraction as Q
from math import factorial
from rational import I, exp, phi
from replay import trig

def reference_exp(x):
    if x<0:
        l,h=reference_exp(-x);return 1/h,1/l
    terms=[Q(x)**k/factorial(k) for k in range(500)]
    error=Q(x)**500/factorial(500)/(1-Q(x,501))
    return sum(terms),sum(terms)+error

def main():
    for x in (-50,-40,-20,-8,-6,-1,0,1,6,8,20,40,50):
        r=exp(x);l,h=reference_exp(x)
        assert r.lo<=l<=h<=r.hi
        assert r.hi-r.lo<Q(1,10**60),(x,r.hi-r.lo)
        p=phi(x)
        pl,ph=((l-1)/x,(h-1)/x) if x>0 else (((h-1)/x,(l-1)/x) if x<0 else (Q(1),Q(1)))
        assert p.lo<=pl<=ph<=p.hi and p.hi-p.lo<Q(1,10**60)
    try:I(I(1),2)
    except AssertionError:pass
    else:raise AssertionError('ambiguous interval constructor accepted')
    assert exp(Q(1,4)).hi<2
    assert exp(Q(1,8)).hi<Q(8,7)
    assert exp(Q(3,2)).hi<6
    assert exp(Q(16,15)).hi<4
    assert 2<exp(Q(1)).lo and exp(Q(1)).hi<3
    assert exp(Q(1,2)).hi<2
    # Simple constants used in Section 6.2, each reduced to a checked enclosure:
    #   log 2 > 1/2      <=>  exp(1/2) < 2          (checked above)
    #   log 3 > 1        <=>  e < 3                 (checked above)
    #   1/e < 1/2        <=>  e > 2                 (checked above)
    #   exp(1/4) < 2, exp(1/8) < 8/7, exp(3/2) < 6, exp(16/15) < 4 (checked above)
    #   sin(1/4) > 1/5                              (checked below)
    #   pi > 3: sin is increasing on [0,pi/2], so pi<=3 would give
    #           sin(1/2) >= sin(pi/6) = 1/2.
    assert trig(Q(1,2)).hi<Q(1,2)
    #   pi < 4: cos is decreasing on [0,pi], 1 < pi, and cos(1)=2cos(1/2)^2-1;
    #           pi>=4 would give cos(1) >= cos(pi/4), i.e. cos(1)^2 >= 1/2.
    c1=2*trig(Q(1,2),True)**2-1
    assert c1.lo>0 and (c1**2).hi<Q(1,2)
    assert 216*3**6*2**3*3**18==488038239039168
    assert (trig(Q(1,4))).lo>Q(1,5)
    # S=sum 2^d (d+1)^(d/4)/d! < 21. For d>=256,
    # factorial(d)>(d/3)^d and (d+1)^(1/4)<=sqrt(d),
    # so the tail is bounded by sum (3/8)^d < 1/100.
    total=Q(0);scale=10**12
    for d in range(256):
        target=(d+1)**d * scale**4
        lo,hi=0,1
        while hi**4<target:hi*=2
        while hi-lo>1:
            mid=(lo+hi)//2
            if mid**4<target:lo=mid
            else:hi=mid
        assert hi**4>=target
        total+=Q(2**d*hi,scale*factorial(d))
    tail=Q(3,8)**256/(1-Q(3,8))
    assert total+tail<21
    assert 2*240*64*81//4==622080
    print('PASS: independent exp/phi enclosures through +/-50, widths < 10^-60; polynomial-tail constants incl. log 2, log 3, pi bounds')
if __name__=='__main__':main()
