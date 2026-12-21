"""Hierarchical grids. Standalone implementation of Theorem D.
No third party packages. All construction and pass/fail tests are integer.
Input JSON: [x,y] for a leaf, or a dict with origin (int pair), axis (nonzero
int pair), X and Y (strictly increasing int lists), and 'children' (row major).
The Y basis is a 90-degree counterclockwise rotation of axis.
Run with no argument for reproducible tests, or grid.py input.json graph.json.
"""
from itertools import combinations
from math import isqrt
from heapq import heappush,heappop
from random import Random
from collections import Counter
from pathlib import Path
import json,sys

def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def minus(a,b):return (a[0]-b[0],a[1]-b[1])
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def neg(a):return -a[0],-a[1]
def cross(a,b):return a[0]*b[1]-a[1]*b[0]
def q(a,b):v=minus(a,b);return dot(v,v)
def require(x,msg):
    if not x:raise ValueError(msg)

def sites(origin,axis,X,Y):
    a,b=axis;u,v=origin
    return [(u+x*a-y*b,v+x*b+y*a) for y in Y for x in X]

def mesh(m,n,P):
    """The 3 sqrt(2) local grid graph. Rows are numbered bottom to top."""
    red=[];kept=[];deg=Counter()
    def keep(i,j):
        kept.append((i,j));deg[i]+=1;deg[j]+=1
    for y in range(n):
        for x in range(m):
            i=y*m+x
            for j,bnd in [(i+1,y==0 or y==n-1)]*(x+1<m)+[(i+m,x==0 or x==m-1)]*(y+1<n):
                if bnd or (x+y)%2:keep(i,j)
                else:red.append((q(P[i],P[j]),i,j))
    for d,i,j in sorted(red):
        if deg[i]<3 and deg[j]<3:keep(i,j)
    require(max(deg.values())<=3,"local overload")
    return kept

def support(m,n,axis,d):
    # Half-open angle quadrants, including ties on the lower endpoint.
    x,y=dot(axis,d),cross(axis,d)
    return ((m-1) if x>0 or (x==0 and y<0) else 0)+m*((n-1) if y>0 or (y==0 and x>0) else 0)

def build(root):
    leaves=[];links=[];stats=Counter()
    def visit(node,ports,depth):
        require(len(ports)<=3,"overload")
        require(all(dot(v,w)<=0 for (_,v),(_,w) in combinations(ports,2)),"angular invariant")
        stats['depth']=max(depth,stats['depth'])
        stats['ports'+str(len(ports))]+=1
        start=len(leaves)
        if isinstance(node,list):
            require(len(node)==2 and all(type(x) is int for x in node),"leaf")
            leaves.append(tuple(node))
            for k,d in ports:links[k].append(start)
            return
        axis=node['axis'];X=node['X'];Y=node['Y'];m,n=len(X),len(Y)
        require(all(type(a) is int for a in X+Y+list(axis)+list(node['origin'])),"integer template")
        require(dot(axis,axis)>0 and X==sorted(set(X)) and Y==sorted(set(Y)),"bad template")
        require(m*n==len(node['children']) and m*n>=2,"size")
        P=sites(node['origin'],axis,X,Y)
        local=mesh(m,n,P);nextports=[[] for _ in P]
        for k,d in ports:nextports[support(m,n,axis,d)].append((k,d))
        for i,j in local:
            k=len(links);links.append([])
            d=minus(P[j],P[i]);nextports[i].append((k,d));nextports[j].append((k,neg(d)))
        for i,c in enumerate(node['children']):
            pos=len(leaves)
            visit(c,nextports[i],depth+1)
            r2=min(q(P[i],p) for j,p in enumerate(P)if j!=i)
            require(all(400*q(P[i],a)<=r2 for a in leaves[pos:]),"child beyond local radius")
    visit(root,[],0)
    return leaves,[tuple(e) for e in links],stats

def audit(P,E):
    n=len(P);Q=10**16
    require(len(set(P))==n,"duplicates")
    require(len({tuple(sorted(e)) for e in E})==len(E),"duplicate edge")
    A=[[] for p in P]
    def orient(i,j,k):return cross(minus(P[j],P[i]),minus(P[k],P[i]))
    for i,j in E:
        require(i!=j,"loop");d=q(P[i],P[j]);w=isqrt(d*Q*Q)+1
        A[i].append((j,w));A[j].append((i,w))
        for k in range(n):
            if k!=i and k!=j:
                require(orient(i,j,k)!=0 or q(P[i],P[k])+q(P[k],P[j])>d,"site in edge")
    require(max(map(len,A))<=3,"degree")
    for (i,j),(v,w) in combinations(E,2):
        require(orient(i,j,v)*orient(i,j,w)>=0 or orient(v,w,i)*orient(v,w,j)>=0,"crossing")
    worst=0
    for i in range(n):
        D={i:0};heap=[(0,i)]
        while heap:
            cost,j=heappop(heap)
            if cost!=D[j]:continue
            for k,w in A[j]:
                nd=w+cost
                if k not in D or nd<D[k]:
                    D[k]=nd;heappush(heap,(nd,k))
        require(len(D)==n,"disconnected")
        for j in range(i):
            dd=q(P[i],P[j])*Q*Q
            require(D[j]*D[j]<=81*dd,"stretch")
            worst=max(worst,D[j]/isqrt(dd))
    return worst

def example(seed,depth,mode):
    rng=Random(seed)
    def expand(c,r,h,root=False):
        if not h or (not root and mode=='mixed' and rng.random()<.55):
            return list(c)
        if mode=='deep':m,n=2,1
        elif mode=='full':m,n=3,3
        elif root:m,n=5,4
        else:m,n=rng.choice([(1,2),(2,1),(1,4),(3,2),(2,2),(2,3),(3,3)])
        d=rng.choice([(1,0),(0,-1),(3,4),(4,-3),(-3,4),(5,12),(-8,-15),(1,14)])
        def offsets(k):
            s=[0]
            for _ in range(1,k):s.append(s[-1]+rng.choice([1,2,3,9,37]))
            return [2*x-s[-1] for x in s]
        X=offsets(m);Y=offsets(n)
        extent=max(isqrt(q(z,(0,0)))+1 for z in sites((0,0),d,X,Y))
        # Leave ten percent for the grandchildren around these references.
        scale=(9*r)//(10*extent);require(scale>0,'scale underflow')
        d=d[0]*scale,d[1]*scale
        P=sites(c,d,X,Y)
        kids=[]
        for p in P:
            R=isqrt(min(q(p,z) for z in P if p!=z))//20
            kids.append(expand(p,R,h-1))
        return dict(origin=c,axis=d,X=X,Y=Y,children=kids)
    return expand((0,0),10**(6*depth+1),depth,True)
if __name__=='__main__':
    if len(sys.argv)>1:
        P,E,meta=build(json.loads(Path(sys.argv[1]).read_text(encoding="utf8")))
        w=audit(P,E)
        Path(sys.argv[2]).write_text(json.dumps(dict(points=P,edges=E)),encoding='utf8')
        print(len(P),len(E),meta,w)
    else:
        for mode,h,n in [('full',2,6),('mixed',3,24),('deep',7,3)]:
            worst=0;count=0;sc=Counter()
            for i in range(n):
                P,E,meta=build(example(267+i,h,mode))
                worst=max(worst,audit(P,E))
                count+=len(P)*(len(P)-1)//2
                sc.update(meta)
            print(mode,h,n,'pairs',count,'nodes with three requests',sc['ports3'],'sample upper',worst,flush=True)
