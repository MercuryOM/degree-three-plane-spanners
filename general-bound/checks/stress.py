"""Independent deterministic counterexample search for R6 01, no R6 imports.
All cuts are odd integers in the permitted open jitter windows, points even.
The grid is lazy and shared per axis. Finite tests do not prove probabilities.
"""
from bisect import bisect_right, bisect_left
from collections import Counter, defaultdict, deque
from itertools import combinations, product
from random import Random
from math import isqrt

if not __debug__:
    raise RuntimeError("use assertions")
S = Counter()
def squared(a,b):
    return sum((x-y)**2 for x,y in zip(a,b))
def ori(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def even(x):
    return x-x%2
def mid(pair):
    return even(sum(pair)//2)
def cell(cuts,x):
    i=bisect_right(cuts,x)-1
    assert 0<=i<len(cuts)-1 and cuts[i]<x<cuts[i+1]
    return cuts[i:i+2]
def inside(U,x):
    return all(a<v<b for (a,b),v in zip(U,x))
def sub(I,J):
    return J[0]<=I[0] and I[1]<=J[1]

class Grid:
    def __init__(self,seed,b=16,depth=13):
        self.b=b
        self.r=[4096*b**i for i in range(depth,-1,-1)]
        self.wall=self.r[0]//2
        self.root=((-self.wall,self.wall),)*2
        self.rng=[Random(100003*seed+i) for i in (0,1)]
        self.memo={}
        self.den=2048*b   # eta=1/den, theta=1/(b*den)
    def cuts(self,j,d,I):
        key=(j,d,I)
        if key not in self.memo:
            lo,hi=I
            w=hi-lo
            r,b=self.r[j],self.b
            m=(4*b*w+3*r-1)//(3*r)
            assert r<=2*w<=2*r and m<=2*b
            a=[lo]
            for i in range(1,m):
                t=lo+i*w//m
                z=r//(110*b)
                v=self.rng[d].randrange(t-z,t+z)|1
                assert abs((v-lo)*m-i*w)*100*b<r*m
                a.append(v)
            a.append(hi)
            assert all(r<=2*b*(q-p)<=2*r for p,q in zip(a,a[1:]))
            self.memo[key]=tuple(a)
        return self.memo[key]
    def boxseq(self,p):
        c=self.root
        assert inside(c,p)
        yield c
        for j in range(len(self.r)-1):
            c=tuple(cell(self.cuts(j,d,c[d]),p[d]) for d in (0,1))
            yield c

def partition(A,B):
    # Compute the next admissible boundary using independent cumulative ranks.
    h=len(A)
    a=[0]; b=[0]
    for x,y in zip(A,B):
        a.append(a[-1]+x); b.append(b[-1]+y)
    cuts=[0]
    while cuts[-1]<h:
        i=cuts[-1]
        e=max(bisect_left(v,v[i]+2) for v in (a,b))
        if e>h:
            if len(cuts)>1: cuts.pop()
            cuts.append(h)
        else: cuts.append(e)
    for i,j in zip(cuts,cuts[1:]):
        assert len(cuts)==2 or min(sum(A[i:j]),sum(B[i:j]))>=2
        o=sum(bool(A[k] and B[k]) for k in range(i,j))
        assert o<=3
        S["overlap_"+str(o)]+=1
    return cuts

def audit(G,P,expect="ok"):
    P=tuple(P)
    n=len(P); b=G.b
    assert all(len({p[d] for p in P})==n for d in (0,1))
    assert all(x%2==0 for p in P for x in p)
    smallest=min(squared(p,q) for p,q in combinations(P,2))
    J=next(i for i,r in enumerate(G.r) if 2*r*r*n**4<smallest)
    S["max_J"]=max(S["max_J"],J)
    W={p:list(G.boxseq(p))[:J+1] for p in P}
    D=[defaultdict(list) for j in range(J+1)]
    for p in P:
        for j,U in enumerate(W[p]): D[j][U].append(p)
    assert len(D[J])==n
    edges=[]; reserved=set(); first={}; bad=set(); assigned={}
    quotient=defaultdict(list)
    for j,r in enumerate(G.r[:J]):
        def source(U,d,x,Bands=None):
            V=[p for p in P if inside(U,p)]
            a,c=([p for p in V if (p[d]<x)==sign] for sign in (True,False))
            if not a or not c: return
            f=1-d
            if min(len(a),len(c))==1:
                for wall in U[f]:
                    if abs(wall)!=G.wall and max(abs(p[f]-wall) for p in V)*G.den<=r:
                        bad.add("strip")
            jobs=[]
            for p,q in product(a,c):
                tag=frozenset((p,q))
                assert tag not in first
                first[tag]=j
                dist=squared(p,q)
                if dist*n**20<r*r: bad.add("early")
                if dist*(G.den*b)**2>=r*r: continue
                k=next(k for k in range(j+1,J+1) if G.r[k]**2<=dist*(G.den*b)**2)
                assert dist*G.den**2<G.r[k]**2
                X,Y=W[p][k],W[q][k]
                if X[f]!=Y[f] or X[d][1]!=x or Y[d][0]!=x:
                    assert expect=="alignment"
                    raise ValueError("alignment")
                jobs.append((k,X,Y,p,q))
            def emit(L,R,typ):
                p=max(L,key=lambda u:u[d]); q=min(R,key=lambda u:u[d])
                assert p[d]<x<q[d]
                for v,sgn in [(p,1),(q,-1)]:
                    assert (v,d,sgn) not in reserved
                    reserved.add((v,d,sgn))
                edges.append((p,q))
                quotient[j,W[p][j]].append((p,q))
                assert W[p][j]==W[q][j] and W[p][j+1]!=W[q][j+1]
                S[typ]+=1
                return p,q
            chosen=[]
            for k,X,Y,p,q in sorted(jobs,reverse=True):
                match=next(((u,v) for u,v in chosen if inside(X,u)),None)
                if not match:
                    match=emit(D[k][X],D[k][Y],"delayed")
                    chosen.append(match)
                    S["delay_"+str(k-j)]+=1
                    S["vertical" if not d else "horizontal"]+=1
                else: S["reused"]+=1
                assert inside(X,match[0]) and inside(Y,match[1])
                assert all(abs(v[d]-x)*G.den<G.r[k] for v in match)
                assigned[frozenset((p,q))]=(k,match)
            if Bands and len(Bands)>1:
                for I in Bands:
                    L=[p for p in a if I[0]<p[1]<I[1]]
                    R=[p for p in c if I[0]<p[1]<I[1]]
                    assert min(len(L),len(R))>=2
                    if not any(u in L for u,v in chosen):
                        emit(L,R,"supplement")
                        if chosen: S["added_alongside_delays"]+=1
            elif not chosen: emit(a,c,"ordinary")
        for U,V in D[j].items():
            if len(V)<2: continue
            X,Y=[G.cuts(j,i,U[i]) for i in (0,1)]
            def col(p): return W[p][j+1][0]
            def row(p): return W[p][j+1][1]
            def vertical_path(C,T):
                # A balanced binary tree for within-column row cuts.
                if len(T)>2:
                    t=len(T)//2
                    source((C,(T[0],T[-1])),1,T[t])
                    vertical_path(C,T[:t+1])
                    vertical_path(C,T[t:])
            def solve(Z,T,H):
                if len(H)<2: return
                base=len(edges)
                if len(Z)==2:
                    vertical_path((Z[0],Z[-1]),T)
                else:
                    A=[p for p in H if p[0]<Z[1]]
                    B=[p for p in H if p[0]>Z[1]]
                    count=[[sum(y<p[1]<yy for p in L) for y,yy in zip(T,T[1:])] for L in (A,B)]
                    idx=partition(*count)
                    bands=[(T[i],T[l]) for i,l in zip(idx,idx[1:])]
                    source(((Z[0],Z[-1]),(T[0],T[-1])),0,Z[1],bands)
                    top=edges[base:]
                    for C in [(Z[0],Z[1]),(Z[1],Z[-1])]:
                        for y,t in bands[:-1]: source((C,(y,T[-1])),1,t)
                    for i,l in zip(idx,idx[1:]):
                        right=[p for p in B if T[i]<p[1]<T[l]]
                        if right and A:
                            entries=[q for p,q in top if q in right]
                            assert entries and all(col(q)==min(map(col,right)) for q in entries)
                            S["checked_entries"]+=1
                        vertical_path((Z[0],Z[1]),T[i:l+1])
                        solve(Z[1:],T[i:l+1],right)
                cells={W[p][j+1] for p in H}
                left=min(map(col,H))
                adj={c:set() for c in cells}
                for p,q in edges[base:]:
                    c1,c2=W[p][j+1],W[q][j+1]
                    adj[c1].add(c2); adj[c2].add(c1)
                starters=sorted(c for c in cells if c[0]==left)
                assert all(y in adj[x] for x,y in zip(starters,starters[1:]))
                h=len(set(map(row,H)))
                for start in starters:
                    steps={start:1}; Q=[start]
                    for v in Q:
                        for z in adj[v]:
                            if z not in steps:
                                steps[z]=steps[v]+1
                                Q.append(z)
                    assert len(steps)==len(cells) and max(steps.values())<=h+3*(len(Z)-1)
                    S["subproblem_starts"]+=1
            solve(X,Y,V)
    assert len(first)==n*(n-1)//2
    assert len(set(map(frozenset,edges)))==len(edges)
    for p,q in edges:
        for v in P:
            if v not in (p,q) and not ori(p,q,v):
                assert sum((a-c)*(b-c) for a,b,c in zip(p,q,v))>0
    for (a,c),(p,q) in combinations(edges,2):
        assert ori(a,c,p)*ori(a,c,q)>=0 or ori(p,q,a)*ori(p,q,c)>=0
    deg=Counter(p for e in edges for p in e)
    assert max(deg.values())<=4 and set(deg)==set(P)
    if max(deg.values())==4:
        assert "strip" in bad
        S["actual_degree4"]+=1
    if expect=="four":
        assert bad=={"strip"} and deg[P[0]]==4
        print("ablation, vertices",P,"edges",edges)
    if bad:
        for kind in sorted(bad): S["excluded_"+kind]+=1
        return
    assert expect=="ok"
    S["accepted"]+=1
    # Construct the routes on the single frozen graph. Each subcall uses
    # only the bridges created by that cell. Enforce the no-repeat invariant.
    neigh=defaultdict(lambda:defaultdict(list))
    for (j,U),E in quotient.items():
        for p,q in E:
            for x,y in [(p,q),(q,p)]:
                neigh[j,U][W[x][j+1]].append((W[y][j+1],x,y))
    for p,q in combinations(P,2):
        tag=frozenset((p,q))
        k=first[tag]; tasks=[(p,q,k)]
        if tag in assigned:
            k,(u,v)=assigned[tag]
            if W[p][k]!=W[u][k]: u,v=v,u
            assert squared(u,v)<=9*G.r[k]**2
            tasks=[(p,u,k),(q,v,k)]
        assert G.r[k]**2<=(G.den*b)**2*squared(p,q)
        used=set()
        while tasks:
            u,v,t=tasks.pop()
            assert W[u][t]==W[v][t]
            if u==v: continue
            assert t<J
            key=t,W[u][t]
            assert key not in used
            used.add(key)
            X,Y=W[u][t+1],W[v][t+1]
            back={X:None}; Q=[X]
            for M in Q:
                if M==Y: break
                for Z,g,h in neigh[key][M]:
                    if Z not in back:
                        back[Z]=M,g,h
                        Q.append(Z)
            visits=1
            while Y!=X:
                Y,g,h=back[Y]
                assert squared(g,h)<=2*G.r[t]**2
                tasks.append((h,v,t+1))
                v=g
                visits+=1
            assert visits<=16*b
            tasks.append((u,v,t+1))
        S["routes"]+=1
        S["route_calls"]+=len(used)
    S["accepted_max_J"]=max(S["accepted_max_J"],J)

def examples():
    for b in (16,23):
        for seed in range(32):
            G=Grid(seed,b)
            x,y=[G.cuts(0,d,G.root[d]) for d in (0,1)]
            rnd=Random(2458+seed)
            s=G.r[1]
            pts=[]
            def add(p):
                v=tuple(map(even,p))
                if all(all(v[d]!=q[d] for d in (0,1)) for q in pts):
                    pts.append(v)
            def paired(d,i,h,k):
                seam=(x,y)[d][i]
                I=(x,y)[1-d][h:h+2]
                for j in range(1,k):
                    w=G.cuts(j,1-d,I)
                    z=len(w)//2
                    I=w[z-1:z+1]
                t=even(G.r[k]//(4*G.den))
                for sign in (-1,1):
                    v=(seam+sign*t,mid(I)+sign*t//3)
                    add(v[::-1] if d else v)
            for h,k in [(1,2),(3,3),(4,1),(4,4),(10,1),(13,3)]:
                paired(0,6,h,k)
            paired(1,7,5,2)
            for i,h in product(range(5,12),range(16)):
                if i<=6 or rnd.randrange(5)==0:
                    add((rnd.randrange(x[i]+s//10,x[i+1]-s//10),
                         rnd.randrange(y[h]+s//10,y[h+1]-s//10)))
            yield "mixed",G,pts
        for seed in range(8):
            G=Grid(500+seed,b)
            t=even(G.r[0]//10000)
            pts=[(t*(47*x-4*y),t*(4*x+47*y)) for x,y in product(range(-4,5),repeat=2)]
            yield "lattice",G,pts
            pts=[(i*t*71,i*t*79) for i in range(-30,31)]
            yield "line",Grid(700+seed,b),pts
            pts=[(t*(53*x-9*y),t*(9*x+53*y)) for x,y in product(range(-65,66),repeat=2) if x*x+y*y==65**2]
            yield "circle",Grid(1000+seed,b),pts
    G=Grid(191,16,320)
    u=2**36
    h=G.wall//2
    yield "deep",G,[(0,0),(u,2*u),(u*3,u*6),(h,-h),(-h,h)]
    # The sixth, distant point makes n^(-10) smaller than the closest ratio.
    G=Grid(692,16)
    x,y=[G.cuts(0,d,G.root[d]) for d in (0,1)]
    c=x[10]-1; s=G.r[1]; t=4*(s//(40*G.den*G.b))
    YY=G.cuts(1,1,y[10:12])
    z=mid(YY[len(YY)//2-1:len(YY)//2+1])
    yield "four",G,[(c-t,z),(c+t,z+even(t//10)),(c-t//2,z-even(s//8)),
                    (c-even(t//4),z+even(s//8)),(c-5*s//4,z-even(s//25)),
                    (mid(x[1:3]),mid(y[16:18]))]
    yield "alignment",G,[(c-t,y[10]-1-t),(c+t,y[10]-1+t)]

if __name__=="__main__":
    for label,G,P in examples():
        old=S["accepted"]
        try:
            audit(G,P,label if label in ("four","alignment") else "ok")
            assert label!="alignment"
        except ValueError as ex:
            if str(ex)!="alignment" or label!="alignment": raise
            S["corner_rejected"]+=1
        if S["accepted"]>old: S["accepted_"+label]+=1
        if label=="deep":
            print("deep case: floor(log2(spread))",isqrt(max(squared(a,b) for a,b in combinations(P,2))//min(squared(a,b) for a,b in combinations(P,2))).bit_length()-1)
    print(dict(sorted(S.items())))
    for k in ("actual_degree4","corner_rejected","accepted_deep","accepted_lattice","accepted_circle",
              "accepted_line","accepted_mixed","horizontal","vertical","delay_4","supplement",
              "added_alongside_delays","reused","overlap_3"):
        assert S[k]>0,k
    assert S["accepted_max_J"]>300
    print("PASS")
