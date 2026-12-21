"""Plane subcubic graph covering every pair at distance at most L.
Integer coordinates, integer L > 0. Only the test code uses floating point.
Usage: python strips.py [input.json] where input is {"L": 5, "points": [[1,2],...]}.
Output indices are zero based. No third-party dependencies.
"""
from itertools import combinations
import json, math, random, sys

def d2(p,q):
    return (p[0]-q[0])**2+(p[1]-q[1])**2

def build(pts,L):
    if type(L)!=int or L<=0 or len(set(map(tuple,pts)))!=len(pts):
        raise ValueError("positive integer range and distinct sites required")
    if not all(type(t) is int for x,y in pts for t in (x,y)):
        raise ValueError("use integer coordinates")
    # A rational rotation with no equal horizontal coordinates.
    t = 2
    while True:
        a,b,c=t*t-1,2*t,t*t+1
        X=[a*x+b*y for x,y in pts]
        if len(set(X))==len(pts):break
        t+=1
    Y=[a*y-b*x for x,y in pts]
    row=[y//(2*L*c) for y in Y]
    ids=range(len(pts))
    order=sorted(ids,key=X.__getitem__)
    edges=set()
    last={}
    for i in order:
        r=row[i]
        if r in last:edges.add(tuple(sorted((last[r],i))))
        last[r]=i
    # A bridge must have an empty closed axis-parallel rectangle.
    # Strict X ordering permits us to inspect just intermediate indices.
    pool=[]
    for lo,i in enumerate(order):
        for hi in range(lo+1,len(pts)):
            j=order[hi]
            if X[j]-X[i]>L*c:break
            if abs(row[i]-row[j])!=1:continue
            ds=d2(pts[i],pts[j])
            if ds>L*L:continue
            bottom,top=sorted((Y[i],Y[j]))
            if any(bottom<=Y[order[k]]<=top for k in range(lo+1,hi)):continue
            pool.append((ds,min(row[i],row[j]),lo,hi))
    chosen={}
    for ds,r,lo,hi in sorted(pool):
        intervals=chosen.setdefault(r,[])
        if any(x<=hi and lo<=y for x,y in intervals):continue
        intervals.append((lo,hi))
        edges.add(tuple(sorted((order[lo],order[hi]))))
    return sorted(edges)

def audit(pts,L,edges):
    n=len(pts)
    def area(i,j,k):
        x,y=pts[i]; u,v=pts[j]; a,b=pts[k]
        return (u-x)*(b-y)-(v-y)*(a-x)
    def check(ok):
        if not ok:raise RuntimeError((pts,L,edges))
    D=[[math.inf]*n for i in range(n)]
    for k in range(n):
        D[k][k]=0
        check(sum(k in e for e in edges)<=3)
        for i,j in edges:
            if k in (i,j):continue
            check(area(i,j,k)!=0 or d2(pts[i],pts[k])+d2(pts[j],pts[k])>d2(pts[i],pts[j]))
    for (i,j),(a,b) in combinations(edges,2):
        check(area(i,j,a)*area(i,j,b)>=0 or area(a,b,i)*area(a,b,j)>=0)
    for i,j in edges:D[i][j]=D[j][i]=math.sqrt(d2(pts[i],pts[j]))
    for k in range(n):
        for i in range(n):
            for j in range(n):D[i][j]=min(D[i][j],D[i][k]+D[k][j])
    sep=min(math.sqrt(d2(p,q)) for p,q in combinations(pts,2))
    ratios=[D[i][j]/math.sqrt(d2(pts[i],pts[j])) for i,j in combinations(range(n),2)
            if d2(pts[i],pts[j])<=L*L]
    worst=max(ratios,default=0)
    check(worst<=1+100*math.sqrt(2)*(L/sep)**2+1e-9)
    return len(ratios),worst

if __name__=="__main__":
    if len(sys.argv)>1:
        with open(sys.argv[1],encoding="utf8") as f:data=json.load(f)
        print(json.dumps(build(data["points"],data["L"])))
    else:
        rng=random.Random(20261220)
        cases=[([(i,0) for i in range(30)],4),([(i,j) for i in range(9) for j in range(7)],2)]
        for _ in range(120):
            cases.append((rng.sample([(i,j) for i in range(-9,10) for j in range(-9,10)],rng.randint(5,46)),rng.randint(1,9)))
        checks=[audit(p,L,build(p,L)) for p,L in cases]
        print("PASS",len(checks),"instances,",sum(a for a,b in checks),"short pairs,",
              "maximum sample ratio",max(b for a,b in checks))
