"""Deterministic local rewrites for Theorem G. No minimum graph solver.
Use python clear.py input.json output.json. Input has distinct integer
'points' and optionally a legal plane 2-spanner ('edges', zero-based).
Only seeding without supplied edges needs scipy. The seed is also audited.
Checks and rewrites use integer predicates, except reporting numeric ratios.
"""
from itertools import combinations
from heapq import heappop,heappush
from fractions import Fraction
from math import isqrt
from functools import cmp_to_key
from pathlib import Path
from random import Random
from collections import Counter
import json,sys

def check(ok,msg):
    if not ok:raise ValueError(msg)
def minus(a,b):return a[0]-b[0],a[1]-b[1]
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def cross(a,b):return a[0]*b[1]-a[1]*b[0]
def side(a,b,c):return cross(minus(b,a),minus(c,a))
def d2(a,b):x,y=minus(a,b);return x*x+y*y
def edge(i,j):return (min(i,j),max(i,j))
def on(a,c,b):return not side(a,b,c) and dot(minus(c,a),minus(c,b))<=0
def touch(a,b,c,d):
    return (side(a,b,c)*side(a,b,d)<0 and side(c,d,a)*side(c,d,b)<0) or (
        on(a,c,b) or on(a,d,b) or on(c,a,d) or on(c,b,d))
def audit(P,E,bound):
    n=len(P);A=[[]for p in P];R=10**14
    for i,j in E:
        check(0<=i<j<n,"bad edge")
        check(not any(on(P[i],P[k],P[j])for k in range(n) if k!=i and k!=j),"vertex on edge")
        w=isqrt(d2(P[i],P[j])*R*R)+1
        A[i].append((j,w));A[j].append((i,w))
    for (i,j),(a,b) in combinations(E,2):
        if len({i,j,a,b})==4:
            check(not touch(P[i],P[j],P[a],P[b]),"crossing")
    worst=0
    for i in range(n):
        D={i:0};heap=[(0,i)]
        while heap:
            w,k=heappop(heap)
            if w!=D[k]:continue
            for j,q in A[k]:
                if j not in D or w+q<D[j]:
                    D[j]=w+q;heappush(heap,(w+q,j))
        check(len(D)==n,'disconnected graph')
        for j in range(i):
            p2=d2(P[i],P[j])*R*R
            check(D[j]**2<=bound*bound*p2,"could not certify stretch")
            worst=max(worst,D[j]/isqrt(p2))
    return worst,max(map(len,A))

def seed(P):
    if all(not side(P[0],P[1],p)for p in P):
        s=sorted(range(len(P)),key=P.__getitem__)
        return {edge(i,j)for i,j in zip(s,s[1:])}
    from scipy.spatial import Delaunay
    return {edge(i,j)for tri in Delaunay(P).simplices.tolist() for i,j in combinations(tri,2)}

def coordinates(P):
    n=len(P);a=8*n*n
    # test slopes on an increasingly fine dyadic mesh in [0,1]
    den=1
    while True:
        for k in ([0,1] if den==1 else range(1,den,2)):
            R=[(x*den+y*k,y*den-x*k)for x,y in P]
            if all(a*a*min(x*x,y*y)>=x*x+y*y for x,y in (minus(p,r) for p,r in combinations(R,2))):
                return R,(den,k)
        den*=2

def hull(candidates,uv):
    H=[]
    for i in sorted(candidates,key=uv.__getitem__):
        while len(H)>=2 and side(uv[H[-2]],uv[H[-1]],uv[i])<0:
            H.pop()
        H.append(i)
    return H

def contact(P,E,B):
    # A visible perpendicular from z gives two right triangles.
    for i,j in sorted(E):
        a,b=P[i],P[j];w=minus(b,a);den=dot(w,w)
        for z,c in enumerate(P):
            if z in (i,j):continue
            delta=minus(c,a);t=dot(w,delta);h=cross(w,delta)
            if not 0<t<den or 32*h*h>=den*min(B[i][z],B[j][z]):continue
            # Homogeneous integer coordinates for testing the open sightline.
            p=(den*a[0]+w[0]*t,den*a[1]+w[1]*t)
            Z=c[0]*den,c[1]*den
            X=[(x*den,y*den)for x,y in P]
            if any(on(Z,x,p) for k,x in enumerate(X) if k!=z):continue
            if any(touch(Z,p,X[l],X[m]) for l,m in E if z not in (l,m) and (l,m)!=(i,j)):continue
            def chain(o,u,bottom):
                # Local coordinates place the right angle at (bottom,0).
                sign=1 if side(P[o],P[u],c)>0 else -1
                v=minus(P[u],P[o]);uv={}
                for k,q in enumerate(P):
                    f=minus(q,P[o]);x,y=dot(f,v),sign*cross(v,f)
                    if 0<=x<=bottom and 0<=bottom*y<=x*abs(h):
                        uv[k]=(x,y)
                route=hull(uv,uv)
                check(route[0]==o and route[-1]==z,'right hull')
                return route
            left,right=chain(i,j,t),chain(j,i,den-t)
            return (i,j),left+right[-2::-1]

def comparable(R,E):
    for o,p in enumerate(R):
        L=[a+b-o for a,b in E if o in (a,b)]
        for sx in (1,-1):
            for sy in (1,-1):
                uv={i:((x-p[0])*sx,(y-p[1])*sy) for i,(x,y) in enumerate(R)}
                V=[i for i in L if min(uv[i])>0]
                V.sort(key=cmp_to_key(lambda i,j:cross(uv[i],uv[j])))
                for z,b in zip(V,V[1:]):
                    u,v=uv[z],uv[b]
                    if (u[0]-v[0])*(u[1]-v[1])<=0:continue
                    if u[0]<v[0]:a=z;xy=uv
                    else:
                        a,b=b,z
                        xy={i:(y,x) for i,(x,y) in uv.items()}
                    # a is steeper and both its coordinates are smaller.
                    verts=[]
                    for i,r in xy.items():
                        if i==o:continue
                        if cross(xy[b],r)>=0 and cross(r,xy[a])>=0 and side(xy[b],xy[a],r)>=0:
                            verts.append(i)
                    low=min(verts,key=lambda i:xy[i][1])
                    path=hull([i for i in verts if xy[i][0]>=xy[low][0]],xy)
                    check(path[0]==low and path[-1]==b and low!=b,'quadrant hull')
                    seq=[o]+path
                    check(all(min(minus(xy[j],xy[i]))>0 for i,j in zip(seq,seq[1:])), 'monotonicity')
                    return edge(o,b),seq

def bottleneck(P):
    B=[[d2(a,b)for a in P]for b in P]
    for k in range(len(P)):
        for x in B:
            for j,y in enumerate(B[k]):
                x[j]=min(x[j],max(x[k],y))
    return B

def check_clusters(P,E,B):
    # Every isolated cluster is the threshold component of one of its sites.
    n=len(P);clusters=set()
    for row in B:
        for r in set(row):
            A=tuple(i for i,v in enumerate(row) if v<=r)
            if len(A)==n or A in clusters:continue
            g=min(d2(P[i],P[j])for i in A for j in range(n)if j not in A)
            if any(256*d2(P[i],P[j])>g for i,j in combinations(A,2)):continue
            clusters.add(A)
            for i,j in E:
                if i in A or j in A:continue
                v=minus(P[j],P[i]);den=dot(v,v)
                for z in A:
                    w=minus(P[z],P[i])
                    if 0<dot(w,v)<den:check(256*cross(w,v)**2>=den*g,'clearance')
    return len(clusters)

def thin(P,E):
    kept=set();adj=[[]for p in P]
    for i,j in sorted(E,key=lambda ij:(d2(P[ij[0]],P[ij[1]]),ij)):
        w=d2(P[i],P[j])
        if any(144*d2(P[t],P[j])<=w for t in adj[i]):continue
        if any(144*d2(P[t],P[i])<=w for t in adj[j]):continue
        kept.add((i,j));adj[i].append(j);adj[j].append(i)
    return kept

def solve(P,E=None):
    check(len(P)>=2 and all(type(x) is int for p in P for x in p)and len(P)==len(set(P)),'input')
    if E is None:E=seed(P)
    E=set(E)
    init=audit(P,E,2)
    B=bottleneck(P);R,axis=coordinates(P)
    stats=Counter()
    while True:
        result=contact(P,E,B)
        if result is None:
            result=comparable(R,E)
            if result is None:break
            stats['fan']+=1
        else:stats['snap']+=1
        e,path=result
        stats['inner']+=len(path)-2
        E.remove(e);E.update(edge(i,j) for i,j in zip(path,path[1:]))
    final=audit(P,E,6)
    clusters=check_clusters(P,E,B)
    out=thin(P,E);small=audit(P,out,11)
    return dict(points=P,axis=axis,before=init,after=final,thinned=small,
                counts=dict(stats),clusters=clusters,edges=sorted(out),intermediate=sorted(E))
def examples():
    rng=Random(474233)
    for n in [8,14,20,28]:
        for _ in range(6):
            pts=rng.sample([(u,v) for u in range(-15,16)for v in range(-15,16)],n)
            yield pts
    # A one-sided chain makes convex-hull edges skim nearby sites.
    for k in range(3,12):
        yield [(1000*i,i*(k-i)) for i in range(k+1)]+[(1000*i+25,500+i*4) for i in range(k)]
    for k in range(3,10):
        yield [(10000*i,j)for i in range(k)for j in (0,1,2)]+[(0,250),(11511,811)]
if __name__=='__main__':
    if len(sys.argv)>1:
        data=json.loads(Path(sys.argv[1]).read_text(encoding='utf8'))
        E=None if 'edges' not in data else {edge(i,j)for i,j in data['edges']}
        out=solve(list(map(tuple,data['points'])),E)
        Path(sys.argv[2]).write_text(json.dumps(out),encoding='utf8')
    else:
        stats=Counter();worst=0
        for P in examples():
            out=solve(P);stats.update(out['counts']);stats['sets']+=1
            stats['clusters']+=out['clusters'];worst=max(worst,out['thinned'][0])
        print(dict(stats),'sample upper',worst)

