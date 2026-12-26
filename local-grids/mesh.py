"""Complete finite tilings including empty cells. Copy once, never to closure."""
from random import Random
from collections import defaultdict,Counter
from itertools import product
if not __debug__:raise SystemExit('need assertions')
def rects(grid):
    X,Y=grid
    return product(zip(X,X[1:]),zip(Y,Y[1:]))
def faces(cells,d,m):
    # keys are normal-line coordinate, with intervals on negative/positive side
    S=defaultdict(lambda:[[],[]]);f=1-d
    for C in cells:
        S[C[d][0]][1].append((C[f],C))
        S[C[d][1]][0].append((C[f],C))
    for a,(L,H) in S.items():
        if a in (0,m):continue
        L.sort();H.sort()
        i=j=0
        while i<len(L) and j<len(H):
            (l,u),A=L[i];(r,v),B=H[j]
            assert max(l,r)<min(u,v)
            yield a,A,B
            i+=int(u<=v);j+=int(v<=u)
        assert i==len(L) and j==len(H)
def test(seed,b=4,J=3):
    rng=Random(seed);M=2*b**J
    root=((0,M),(0,M));cells=[root];stats=Counter()
    for k in range(1,J+1):
        r=M//b**k;I=[];old={};U={}
        for C in cells:
            grid=[]
            for i,(a,c) in enumerate(C):
                assert (c-a)%r==0
                start=rng.choice((r,r//2))
                grid.append([a]+list(range(a+start,c,r))+[c])
            for W in rects(grid):
                old[W]=C;I.append(W);U[W]=[set(V) for V in W]
        # Read only the common refinement of initial cells on old walls.
        for d in (0,1):
            f=1-d
            for a,C,D in faces(I,d,M):
                if old[C]==old[D]:continue
                for X,Y in ((C,D),(D,C)):
                    for x in Y[f]:
                        if X[f][0]<x<X[f][1]:U[X][f].add(x)
        nextp={};cells=[]
        for C in I:
            stats['two_axes']+=int(all(len(Z)>2 for Z in U[C]))
            for V in rects(tuple(sorted(Z) for Z in U[C])):
                nextp[V]=old[C];cells.append(V)
                assert all(r<=2*(c-a)<=2*r for a,c in V)
        assert sum((x[1]-x[0])*(y[1]-y[0]) for x,y in cells)==M*M
        for d in (0,1):
            for a,C,D in faces(cells,d,M):
                if nextp[C]!=nextp[D]:
                    stats['interfaces']+=1
                    assert C[1-d]==D[1-d]
                elif C[1-d]!=D[1-d]:stats['T_junctions']+=1
        stats['tiles']+=len(cells)
    return stats
if __name__=='__main__':
    S=Counter()
    for i in range(12):S.update(test(i))
    assert S['T_junctions'] and S['interfaces'] and S['two_axes']
    print('complete tiling checks',dict(S))
    print('PASS')
