"""Finite test of the 03--07 rectangle construction.
Integer coordinates, including ties. Auxiliary walls are even and sites odd.
The small grids test the combinatorial claims, not the huge existence constants."""
from collections import Counter,defaultdict
from itertools import combinations,product,pairwise
from random import Random
from fractions import Fraction as F
import json
from verify import audit,norm2

def split(S,P,box,d,cc,sources,r):
    out=[]
    for c in cc:
        L=frozenset(i for i in S if P[i][d]<c)
        R=S-L
        assert all(P[i][d]>c for i in R)
        if L and R:
            sources.append((d,c,L,R,r))
        B=list(box)
        B[d]=(box[d][0],c)
        out.append((tuple(B),L))
        B[d]=(c,box[d][1])
        box=tuple(B)
        S=R
    return out+[(box,S)]

def grid(P,box,S,X,Y,sources,r):
    for B,U in split(S,P,box,0,X,sources,r):
        yield from split(U,P,B,1,Y,sources,r)

def neighbors(cells):
    sides=defaultdict(lambda:[[],[]])
    for box in cells:
        for d in (0,1):
            for s,z in enumerate(box[d]):
                sides[d,z][s].append(box)
    for (d,z),(R,L) in sides.items():
        for U,V in product(L,R):
            a,b=U[1-d]; c,e=V[1-d]
            if max(a,c)<min(b,e):yield d,z,U,V

def run(P,seed,J,full=False):
    n=len(P)
    rng=Random(seed)
    C=Counter()
    C['points']=n
    C['pairs']=n*(n-1)//2
    C['tied_projections']=sum(n-len(set(t)) for t in zip(*P))
    ids=frozenset(range(n))
    rad=4**J
    assert all(abs(v)<rad and v%2 for p in P for v in p)
    root=((-rad,rad),)*2
    cells={root:ids}
    sources=[]
    cand=[]
    for k in range(1,J+1):
        r=2*4**(J-k)
        # Only half-steps at levels where they are even.
        cuts={}
        for B in cells:
            gridcuts=[]
            for a,b in B:
                phase=r//2 if k<J and rng.getrandbits(1) else r
                gridcuts.append(list(range(a+phase,b,r)))
            cuts[B]=gridcuts
        # Determine copied cuts directly on the boundary of each initial cell.
        requests=defaultdict(set)
        for d,z,U,V in neighbors(cells):
            for A,B in ((U,V),(V,U)):
                lo,hi=A[1-d]
                for t in (B[1-d][0],*cuts[B][1-d],B[1-d][1]):
                    if lo<t<hi and t not in cuts[A][1-d]:
                        requests[A,d,z].add(t)
        new={}
        owner={}
        for A,sites in cells.items():
            for box,T in grid(P,A,sites,*cuts[A],sources,r):
                if not full and not T:continue
                cc=[]
                for d in (0,1):
                    lo,hi=box[d]
                    cc.append(sorted({v for z in box[1-d] for v in requests.get((A,1-d,z),()) if lo<v<hi}))
                if any(cc): C['copy']+=1
                if all(cc): C['double_copy']+=1
                for B,S in grid(P,box,T,*cc,sources,r):
                    if S or full:
                        assert B not in new
                        assert all(r<=2*(b-a)<=2*r for a,b in B)
                        new[B]=S
                        owner[B]=A
        if full:
            assert sum((b-a)*(d-c) for ((a,b),(c,d)) in new)==4*rad**2
        cells=new
        for d,z,U,V in neighbors(cells):
            if owner[U]!=owner[V]:
                assert U[1-d]==V[1-d]
                C['aligned']+=1
            elif U[1-d]!=V[1-d]: C['T']+=1
            if U[1-d]!=V[1-d]:continue
            L,R=cells[U],cells[V]
            if len(L)>1 and len(R)>1:
                cand.append((k,d,z,L,R,r))
        C['cells']+=len(cells)
    assert all(len(t)<=1 for t in cells.values()) and len(sources)==n-1
    E=[]; chosen=[]; ownership={}
    for d,z,L,R,r in sources:
        eligible=[t for t in cand if t[1]==d and t[2]==z and t[3]<=L and t[4]<=R]
        items=[t for t in eligible if not any(u[0]>t[0] and u[3]<=t[3] and u[4]<=t[4] for u in eligible)]
        for t in eligible:
            assert any(u[3]<=t[3] and u[4]<=t[4] for u in items)
        C['eligible']+=len(eligible)
        C['delayed']+=len(items)
        C['multi']+=int(len(items)>1)
        if not items:
            items=[(-1,d,z,L,R,r)]
            C['ordinary']+=1
        for k,_,_,A,B,t in items:
            key=lambda i:(P[i][d],P[i][1-d])
            i,j=max(A,key=key),min(B,key=key)
            C['ties_used']+=int(sum(P[v][d]==P[i][d] for v in A)>1 or sum(P[v][d]==P[j][d] for v in B)>1)
            E.append((i,j))
            chosen.append((A,B,t))
            for u,v in product(A,B):
                pair=tuple(sorted((u,v)))
                assert pair not in ownership
                ownership[pair]=(i,j)
        for a,b in product(L,R):
            # A separating wall must separate the endpoints strictly,
            # including inputs with repeated projections.
            assert P[a][d]<z<P[b][d]
    assert C['eligible']==len(cand)
    C['unique_block_pairs']=len(ownership)
    C['graphs']=1
    C['edges']=len(E)
    C['full']=int(full)
    C['stretch_milli']=audit(P,E)
    return C

if __name__=='__main__':
    assert __debug__
    tot=Counter()
    rng=Random(172927)
    cases=[]
    for k in range(12):
        Q=rng.sample(list(product(range(-63,64,2),repeat=2)),85)
        cases.append((Q,3,True))
    for k in range(20):
        Q=set()
        for i in range(10):
            u,v=rng.choices(range(-70,71),k=2)
            for j in range(15):
                Q.add((2*(u+rng.randrange(-10,11))+1,2*(v+rng.randrange(-10,11))+1))
        cases.append((sorted(Q),4,False))
    for size in (3,6,11):
        Q=[(2*i+1,2*j+1) for i in range(-size,size) for j in range(-size,size)]
        cases.append((Q,3,False))
    for k in range(12):
        Q=set()
        for t in (1,5,15,31,63,127,255,511):
            for i in range(5):
                u=rng.randrange(-t,t+1,2)
                Q.update([(u,t),(-u,-t),(t,-u),(-t,u)])
        cases.append((sorted(Q),5,False))
    for k,(P,J,full) in enumerate(cases):
        c=run(P,k+500,J,full)
        tot['max_stretch_milli']=max(tot['max_stretch_milli'],c.pop('stretch_milli'))
        tot.update(c)
    print(json.dumps(tot,sort_keys=True,indent=2))
