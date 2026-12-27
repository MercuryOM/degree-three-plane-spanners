"""Local instantiations of the density/selection lemmas and the corrected failure case."""
from fractions import Fraction as F
from collections import Counter
from random import Random
from itertools import pairwise
from math import isqrt
import json
from density import weights,l1
from verify import cases
from slabs import blocks

def constants():
    a=F(1,10000)
    b=10**8
    N=10**4*b/a**2
    assert a*b>1000 and 30+1 < 20*b and 1+(b+8)/a<N
    assert 1/(F(4,3)+1/(a*b))>F(74,100)
    assert F(74,100)-F(8,100)>a and F(3,4)+F(8,100)<1
    assert 2*F(3,4)*b/(b-1)<2
    # At A=1, the forbidden fraction bounds for all A>=1 also follow by cancellation.
    L=10**6*b
    theta=1/(10**6*N*L)
    assert theta<a/100
    assert 8*a+60*F(b,L)+N*(6*L+2)*theta<F(2,1000)
    assert 3**2*(1-F(1,99))**2>8*(1+F(1,99))**2
    assert 6*(1+F(1,99))/(1-F(1,99))/(1-F(4,100))<8
    assert 8*10**3*10**10*2==16*10**13

def density_test(P,r,L,C):
    # All forbidden intervals for (M). A block with mass m may fail only at
    # centers within m/L of BOTH extreme coordinates.
    w=[u+v for u,v in zip(weights(P,1,r),weights(P,-1,r))]
    for i in range(1,len(P)):
        z=l1(P[i],P[i-1])
        w[i]+=z
        w[i-1]+=z
    X=sorted(zip([p[0] for p in P],w))
    bad=[]
    for i,(x,_) in enumerate(X):
        m=0
        for y,z in X[i:]:
            m+=z
            if (y-x)*L<2*m:
                bad.append((y*L-m,x*L+m))
    merged=[]
    for u,v in sorted(bad):
        if not merged or merged[-1][1]<u: merged.append([u,v])
        else: merged[-1][1]=max(merged[-1][1],v)
    assert sum(v-u for u,v in merged)<=6*sum(w)
    for (_,u),(v,_) in pairwise(merged):
        if v==u: continue
        # Choose midpoints of all complementary intervals. Test (M) at every jump.
        t=(u+v)
        radii=sorted({abs(2*L*x-t) for x,z in X})
        for d in radii:
            assert 2*sum(z for x,z in X if abs(2*L*x-t)<=d)<=d
            ys=sorted(y for x,y in P if abs(2*L*x-t)<=d)
            length=2*d+sum(min(2*d,2*L*(b-a)) for a,b in pairwise(ys))
            assert length<=(6*L+2)*d
            C['jump_radii']+=1
        C['allowed_centers']+=1
    C['forbidden_blocks']+=len(bad)
    C['unions']+=1

def regression():
    # For the earlier false claim: a point must be in the annulus [r/8,r/4].
    P,lab=next((P,lab) for name,P,lab in cases() if name=='lacunary')
    marks=[]
    blocks(P,lab,marks)
    r=F(2203423306063105,2)
    c=F(1000030)
    assert any(z==c and s==r for _,_,z,s in marks)
    assert 0<c-P[0][1]<r/300000
    gaps=[c-y for (x,y),t in zip(P,lab) if y<c and t==lab[0]]
    assert not any(r/8<g<r/4 for g in gaps)
    assert sum(g<r/4 for g in gaps)>=2
    return len(gaps)

if __name__=='__main__':
    assert __debug__
    constants()
    C=Counter()
    C['annulus_regression']=regression()
    rng=Random(903)
    for k in range(150):
        P=[(rng.randrange(-90,91),i) for i in range(18)]
        rng.shuffle(P)
        for L in (40,200,10**14):
            density_test(P,200,L,C)
    print(json.dumps(C,sort_keys=True,indent=2))
