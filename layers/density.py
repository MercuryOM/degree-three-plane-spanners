"""Tests for section 06. Every comparison uses integer weights and coordinates.
L1 is used as an upper bound on Euclidean length throughout the tests."""
from itertools import product, permutations, combinations
from random import Random
from collections import Counter
from fractions import Fraction
import json

def l1(p,q):
    return sum(abs(a-b) for a,b in zip(p,q))

def weights(P,sgn,r):
    n=len(P)
    parent=list(range(n))
    def find(i):
        while parent[i]!=i:
            i=parent[i]
        return i
    key=lambda i:(sgn*P[i][0],sgn*P[i][1])
    life=[None]*n
    marked=set()
    for i in sorted(range(n),key=key):
        marked.add(i)
        for v in [i-1,i+1]:
            if v in marked:
                p,q=sorted([find(v),find(i)],key=key)
                assert p!=q and life[q] is None
                parent[q]=p
                life[q]=sgn*(P[i][0]-P[q][0])
    # Compare with an independent enumeration of the first threshold
    # permitting a walk from i to an earlier vertex.
    for i in range(n):
        levels=[max(key(k)[0] for k in range(min(i,j),max(i,j)+1))
                for j in range(n) if key(j)<key(i)]
        assert life[i]==(min(levels)-key(i)[0] if levels else None)
    assert sum(t or 0 for t in life)<=sum(abs(p[0]-q[0]) for p,q in zip(P,P[1:]))
    return [r if t is None else t for t in life]

def trial(P,stats):
    n=len(P)
    W=sum(l1(a,b) for a,b in zip(P,P[1:]))
    r=100*(W+10)
    w=[a+b for a,b in zip(weights(P,1,r),weights(P,-1,r))]
    for i in range(n-1):
        d=l1(P[i],P[i+1])
        w[i]+=d
        w[i+1]+=d
    assert sum(w)<=4*W+2*r
    stats['tours']+=1
    xs=sorted({p[0] for p in P})
    for u,v in zip(xs,xs[1:]):
        c=(u+v)//2
        assert u<c<v
        radii=sorted(set(abs(x-c) for x,_ in P))
        # Minimal integer L for (M), found at the jump radii.
        L=max((sum(t for (x,y),t in zip(P,w) if abs(x-c)<=z)+z-1)//z for z in radii)
        stats['cuts']+=1
        for t in radii:
            ys=sorted(y for x,y in P if abs(x-c)<=t)
            forbid=2*t+sum(min(2*t,b-a) for a,b in zip(ys,ys[1:]))
            assert forbid<=(6*L+2)*t
            stats['corner_windows']+=1
        for i,p in enumerate(P):
            t=abs(p[0]-c)
            if L*t>=r: continue
            choices=[q for q in P if q!=p and (q[0]-c)*(p[0]-c)>0]
            assert choices and min(l1(p,q) for q in choices)<=L*(L+1)*t
            stats['partners']+=1
            if all((P[j][0]-c)*(p[0]-c)<0 for j in (i-1,i+1) if 0<=j<n):
                stats['isolated_in_tour']+=1

if __name__=='__main__':
    assert __debug__
    stats=Counter()
    for xs in product(range(3),repeat=6):
        trial([(8*x,2*i) for i,x in enumerate(xs)],stats)
    for xs in permutations(range(6)):
        trial([(12*x,i%2) for i,x in enumerate(xs)],stats)
    rng=Random(6527)
    for _ in range(100):
        # Two far sentinels keep the first and last lifetime weights
        # outside a narrow window around many repeated central projections.
        P=[(10**6,2),(-10**6,1)]+[(2*rng.randrange(11),i) for i in range(2,24)]
        rng.shuffle(P)
        trial(P,stats)
    print(json.dumps(stats,sort_keys=True,indent=2))
