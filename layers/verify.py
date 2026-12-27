"""Exact geometric audit of slab graphs. Run python -B verify.py with assertions on."""
from itertools import combinations,product
from fractions import Fraction as F
from random import Random
from math import isqrt
from collections import Counter
from heapq import heappop,heappush
import json
from slabs import blocks,norm2

def orient(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])

def audit(P,E):
    n=len(P)
    V=range(n)
    assert len({tuple(sorted(e)) for e in E})==len(E)
    adj=[[] for _ in P]
    for i,j in E:
        assert i!=j
        a,b=P[i],P[j]
        for t,c in enumerate(P):
            if i!=t!=j and not orient(a,b,c):
                assert any((c[k]-a[k])*(c[k]-b[k])>0 for k in range(2))
        w=isqrt(norm2(P,i,j)*10**12-1)+1
        adj[i].append((j,w))
        adj[j].append((i,w))
    for (i,j),(k,l) in combinations(E,2):
        if i in (k,l) or j in (k,l): continue
        a,b,c,d=P[i],P[j],P[k],P[l]
        assert orient(a,b,c)*orient(a,b,d)>=0 or orient(c,d,a)*orient(c,d,b)>=0
    assert max(map(len,adj))<=3
    upper=1000
    for i in V:
        ds=[None]*n
        pq=[(0,i)]
        while pq:
            d,u=heappop(pq)
            if ds[u] is not None: continue
            ds[u]=d
            for v,w in adj[u]:
                if ds[v] is None: heappush(pq,(d+w,v))
        assert None not in ds
        for j in range(i):
            # ceil(1000 * conservative shortest length / true distance)
            a=ds[j]**2
            b=norm2(P,i,j)*10**6
            upper=max(upper,isqrt((a-1)//b)+1)
    return upper

def check(P,lab,events,cells,guide):
    h=len(set(lab))
    eta=F(1,100000*h)
    splits=0
    short=0
    charge=set()
    span=F(0)
    leaders=[]
    for e,(kind,A,B,r,c) in enumerate(events):
        assert A.isdisjoint(B)
        assert all(i in A and j in B for i,j in guide[e])
        each=min(norm2(P,i,j) for i,j in guide[e])
        leaders.append((A|B,isqrt(each*10**12-1)+1))
        colors={lab[i] for i in A}&{lab[i] for i in B}
        if kind=='V':
            assert not colors
        if colors:
            C=min(colors)
            i=max((i for i in A if lab[i]==C),key=lambda l:P[l][1])
            j=min((j for j in B if lab[j]==C),key=lambda l:P[l][1])
            assert (i,j) not in charge
            charge.add((i,j))
            assert all(lab[k]!=C or not(P[i][1]<P[k][1]<P[j][1]) for k in range(len(P)))
            span+=P[j][1]-P[i][1]
        for i,j in product(A,B):
            splits+=1
            d2=norm2(P,i,j)
            if kind=='V': assert d2>(8*r)**2
            else:
                assert each<=(240*h/eta)**2*d2
                if d2<=(eta*r/4)**2:
                    t=r/4
                    while d2<=(eta*t/4)**2: t/=4
                    L,R=[next(S for S,s in cells if s==t and v in S) for v in (i,j)]
                    assert len(L)>=2 and len(R)>=2
                    assert any(a in L and b in R for a,b in guide[e])
                    short+=1
    assert splits==len(P)*(len(P)-1)//2 and span<=h*cells[0][1]
    for S,s in cells:
        if len(S)<2: continue
        total=sum(d for T,d in leaders if T<=S)
        assert total<=(500*h*h/eta*s)*10**6+len(S)
    return short,len(charge)

def rotate(P): # similarities, including cases with repeated horizontal or vertical coordinates
    for k in range(1001,1001+len(P)**2+2):
        Q=[(k*x-y,x+k*y) for x,y in P]
        if all(len(set(t))==len(P) for t in zip(*Q)): return Q
    raise AssertionError

def cases():
    # Small exhaustive labelled instances on three vertical lines. One row mandatory per line.
    for mask in range(1,512):
        P=[(i*3,j*5) for i,j in product(range(3),repeat=2) if mask>>(i*3+j)&1]
        if len(P)>1 and len({x for x,y in P})==3:
            yield 'three_lines',rotate(P),[x for x,y in P]
    rng=Random(1227)
    for t in range(45):
        P=[]; lab=[]
        for i in range(3+t%8):
            a=rng.randrange(-7,8)
            v=rng.randrange(-4000,4001)
            for y in sorted(rng.sample(range(-500,501),8+t%7)):
                p=(v+a*y,10*y)
                if p in P: continue
                P.append(p); lab.append(i)
        yield 'intersecting_lines',rotate(P),lab
    for t in range(36):
        P=[]; lab=[]
        for i in range(3+t%6):
            v=rng.randrange(-75,76)
            for y in range(24):
                v+=rng.randrange(-9,10)
                if rng.random()<0.25 or (v,10*y) in P: continue
                P.append((v,10*y));lab.append(i)
        yield 'woven',rotate(P),lab
    for t in range(7):
        P=[]; lab=[]
        for i in range(3+t):
            for k in range(0,11):
                # Include close pairs at the middle of a very tall parent row.
                for a in (-1,1):
                    p=(i*10**6+k*3, a*4**(2*k))
                    P.append(p);lab.append(i)
        yield 'lacunary',rotate(P),lab
    # Huge extremes force extremely deep H requests. Dense individual columns
    # leave a partner in the same block. Ensure a second column supplies bridges.
    for t in (19,24,29,36,45,50):
        p0=4**t
        for k in (1,2,5):
            P=[];lab=[]
            for i in range(k):
                for j in range(2*t-4):
                    for a in (-1,1):
                        P.append((i*10**7,a*2**j+13*i));lab.append(i)
            P.extend([(0,p0),(0,-p0)])
            lab.extend([0,0])
            # A tiny rational similarity avoids all projection ties.
            u=p0*p0+117
            yield 'deep',[(u*x-y,u*y+x) for x,y in P],lab

if __name__=='__main__':
    assert __debug__
    C=Counter()
    for name,P,labels in cases():
        E,events,cells,guide,c=blocks(P,labels)
        bound=audit(P,E)
        near,charged=check(P,labels,events,cells,guide)
        C['max_depth']=max(C['max_depth'],c.pop('depth'))
        C['max_stretch_ceiling_in_thousandths']=max(C['max_stretch_ceiling_in_thousandths'],bound)
        C['max_n']=max(C['max_n'],len(P))
        C[name]+=1
        C.update(c)
        C.update(graphs=1,vertices=len(P),edges=len(E),cells=len(cells),
                 pairs=len(P)*(len(P)-1)//2,tiny_across_H=near,charged=charged)
    print(json.dumps(C,sort_keys=True,indent=2))
