"""Integer checks for 01. No external imports, no write. python -B verify.py."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt
from random import Random
from heapq import heappush,heappop
if not __debug__:raise SystemExit('assertions must be on')

def sq(p,q):return (p[0]-q[0])**2+(p[1]-q[1])**2
def orient(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def within(i,j):return i[0]<=j[0] and j[1]<=i[1]
def verify_graph(P,E,S):
    assert len(set(map(frozenset,E)))==len(E)
    deg=Counter(p for e in E for p in e)
    assert set(deg)==set(P) and max(deg.values())<=3
    G=defaultdict(list)
    for p,q in E:
        assert p!=q
        for x in P:
            if x!=p and x!=q and orient(p,q,x)==0:
                assert (x[0]-p[0])*(x[0]-q[0])>0
        w=isqrt(10**8*sq(p,q)-1)+1
        G[p].append((q,w));G[q].append((p,w))
    for (p,q),(r,s) in combinations(E,2):
        assert orient(p,q,r)*orient(p,q,s)>=0 or orient(r,s,p)*orient(r,s,q)>=0
    for p in P:
        D={p:0};Q=[(0,p)]
        while Q:
            w,x=heappop(Q)
            if w!=D[x]:continue
            for y,a in G[x]:
                if w+a<D.get(y,10**100):
                    D[y]=w+a;heappush(Q,(w+a,y))
        assert len(D)==len(P)
        for q in P:
            if q==p:continue
            v=1+isqrt((D[q]**2-1)//(10**8*sq(p,q)))
            S['max_integer_stretch_bound']=max(S['max_integer_stretch_bound'],v)
    S['graphs']+=1;S['sites']+=len(P);S['ordered_pairs']+=len(P)*(len(P)-1)
    S['edges']+=len(E);S['cycles_rank']+=len(E)-len(P)+1

def blocks(A,B,lo,hi):
    left=lo;s=t=0;out=[]
    for i in range(lo,hi):
        s+=A[i];t+=B[i]
        if min(s,t)>=2:
            out.append((left,i+1));left=i+1;s=t=0
    if not out:return [(lo,hi)]
    out[-1]=out[-1][0],hi
    return out

def exhaustive():
    # states 0,1,>=2 for each side of each row, separately
    count=0;maxov=0;arg=None
    for h in range(1,7):
        for a in product(range(3),repeat=2*h):
            A=a[:h];B=a[h:];I=blocks(A,B,0,h);count+=1
            assert I[0][0]==0 and I[-1][1]==h and all(x[1]==y[0] for x,y in zip(I,I[1:]))
            for l,u in I:
                if len(I)>1:assert min(sum(A[l:u]),sum(B[l:u]))>=2
                ov=sum(bool(A[i] and B[i]) for i in range(l,u))
                assert ov<=3
                if ov>maxov:maxov=ov;arg=(A,B,I)
    assert maxov==3
    print('row states',count,'max overlap',maxov,'example',arg)
class Reject(Exception):pass

def trial(P,b=16,R=2**24,origin=(0,0),den=100,attack=False):
    # The two axes have cuts at origin[i]+1/3+z*r/b in unscaled units.
    # Every coordinate/box is scaled to integer. theta=1/(den*b), eta=1/den.
    assert len(P)==len(set(P)) and all(len({p[d] for p in P})==len(P) for d in (0,1))
    L=1
    while L<len(P)**2*2:L*=b
    pts=[tuple(3*L*v for v in p) for p in P]
    raw=dict(zip(pts,P))
    r=3*L*R; lower=[L*(3*z+1)-r//2 for z in origin]
    assert all(lower[d]<p[d]<lower[d]+r for p in pts for d in (0,1))
    scales=[r];cells=[];boxes=[]
    while True:
        D=defaultdict(list);F={}
        for p in pts:
            box=tuple((p[d]-(p[d]-lower[d])%r,p[d]-(p[d]-lower[d])%r+r) for d in (0,1))
            assert all(box[d][0]!=p[d] for d in (0,1))
            D[box].append(p);F[p]=box
        cells.append(D);boxes.append(F)
        if r<=3*L*den*b and all(len(a)==1 for a in D.values()):break
        assert r%b==0
        r//=b;scales.append(r)
    S=Counter();E=[];trace=[]
    # All candidates use the *exact* Euclidean threshold via squares.
    def side(a,d,f):return (max if f else min)(a,key=lambda p:p[d])
    for j in range(len(cells)-1):
        r=scales[j];z=r//b
        for box,P0 in cells[j].items():
            if len(P0)<2:continue
            rootE=len(E)
            def grid(p,d):return (p[d]-box[d][0])//z
            def bridge(d,A,B,kind,land=j):
                assert A and B
                p=side(A,d,True);q=side(B,d,False)
                assert p[d]<q[d]
                E.append((p,q));S[kind]+=1
                if attack:trace.append((raw[p],raw[q],d,j,land,kind))
            def cut(V,d,h,X,Y,groups=None):
                f=1-d;t=box[d][0]+h*z
                A=[p for p in V if p[d]<t];B=[p for p in V if p[d]>t]
                assert len(A)+len(B)==len(V)
                if not A or not B:return A,B
                if min(len(A),len(B))==1:
                    lo,hi=(X,Y)[f]
                    if (max(p[f] for p in V)-box[f][0]-lo*z)*den<=r or (box[f][0]+hi*z-min(p[f] for p in V))*den<=r:
                        if not attack:raise Reject('strip')
                        S['strip_ignored']+=1
                nom=[];best={}
                for p,q in product(A,B):
                    cost=sq(p,q)*(den*b)**2
                    if cost>=r*r:continue
                    k=j+1
                    while scales[k]**2>cost:k+=1
                    C,F=boxes[k][p],boxes[k][q]
                    if C[f]!=F[f] or C[d][1]!=t or F[d][0]!=t:raise Reject('alignment')
                    I=C[f];nom.append((I,k,C,F))
                    if I not in best or best[I][0]<k:best[I]=(k,C,F)
                todo={I:v for I,v in best.items() if not any(J!=I and within(I,J) for J in best)}
                S['merged']+=len(nom)-len(todo)
                for I,k,C,F in nom:
                    assert any(l>=k and within(I,J) and within(C[d],G[d]) and within(F[d],H[d]) for J,(l,G,H) in todo.items())
                if len(todo)>1:S['multi_delayed']+=1
                if len({k for k,C,F in todo.values()})>1:S['distinct_targets']+=1
                for I,(k,C,F) in todo.items():
                    bridge(d,cells[k][C],cells[k][F],'delayed',k)
                    S['max_delay']=max(S['max_delay'],k-j)
                    S['x_delayed' if d==0 else 'y_delayed']+=1
                if groups and len(groups)>1:
                    S['multi_band_sources']+=1
                    assert d==0
                    added=0
                    for l,u in groups:
                        I=(box[f][0]+l*z,box[f][0]+u*z)
                        if any(within(I,J) for J in todo):continue
                        C=[p for p in A if l<=grid(p,1)<u];F=[p for p in B if l<=grid(p,1)<u]
                        assert min(len(C),len(F))>=2
                        bridge(d,C,F,'added');added+=1
                    if added and todo:S['mixed_sources']+=1
                elif not todo:bridge(d,A,B,'ordinary')
                return A,B
            def bands(V,X,I):
                parts=[]
                for l,u in I[:-1]:
                    U,V=cut(V,1,u,X,(l,I[-1][1]))
                    parts.append(U)
                return parts+[V]
            def column(V,X,Y):
                l,u=Y
                if len(V)>1:bands(V,X,[(i,i+1) for i in range(l,u)])
            def solve(V,i,Y):
                if len(V)<2:return
                if i==b-1:column(V,(i,b),Y);return
                a=Counter(grid(p,1) for p in V if grid(p,0)==i)
                c=Counter(grid(p,1) for p in V if grid(p,0)>i)
                I=blocks(a,c,*Y)
                A,B=cut(V,0,i+1,(i,b),Y,I)
                U=bands(A,(i,i+1),I);W=bands(B,(i+1,b),I)
                for A1,B1,G in zip(U,W,I):
                    column(A1,(i,i+1),G)
                    solve(B1,i+1,G)
                # Below we test the quotient of the entire starting cell.
                # Recursive entries are tested separately in stress.py.
            solve(P0,0,(0,b))
            H={boxes[j+1][p]:set() for p in P0}
            for p,q in E[rootE:]:
                X,Y=boxes[j+1][p],boxes[j+1][q]
                assert X!=Y
                H[X].add(Y);H[Y].add(X)
            a=min(X[0] for X in H)
            for start in H:
                if start[0]!=a:continue
                D={start:1};Q=[start]
                for x in Q:
                    for y in H[x]:
                        if y not in D:D[y]=D[x]+1;Q.append(y)
                assert len(D)==len(H)
                assert max(D.values())<=len({v[1] for v in H})+3*b
                S['quotient_sources']+=1
                S['max_root_visits']=max(S['max_root_visits'],max(D.values()))
    if attack:return S,trace
    verify_graph(P,[(raw[p],raw[q]) for p,q in E],S)
    return S

def examples():
    rng=Random(210651)
    for b in (4,16):
        for i in range(75):
            n=rng.randrange(10,75)
            p=list(zip(rng.sample(range(-8000000,8000000),n),rng.sample(range(-8000000,8000000),n)))
            yield p,b,(0,0),'random'
        for i in range(25):
            p=[(-10,3756739),(10,3756752),(-2240,-1252313),(3300,-1251082),(-5,3756742),
               (2300000,-32),(2300012,17),(-307,2754580),(567,2754592)]
            for k in range(40):
                while True:
                    q=tuple(rng.randrange(-8000000,8000000) for _ in (0,1))
                    if all(q[d]!=u[d] for u in p for d in (0,1)):break
                p.append(q)
            yield p,b,(0,0),'targeted'
        for i in range(10):
            p=[(j*211129,j*153941) for j in range(-17,18)]
            yield p,b,(rng.randrange(-100000,100000),rng.randrange(-100000,100000)),'collinear'
            p=[((x*1234-y*213)*58,(x*213+y*1234)*58) for x in range(-65,66) for y in range(-65,66) if x*x+y*y==65**2]
            yield p,b,(rng.randrange(-300000,300000),rng.randrange(-300000,300000)),'cocircular'
            p=[(x*800000-y*527,y*800000+x*527) for x,y in product(range(-5,6),repeat=2)]
            yield p,b,(rng.randrange(-300000,300000),rng.randrange(-300000,300000)),'lattice'
if __name__=='__main__':
    exhaustive()
    S=Counter();rejected=Counter()
    for P,b,O,kind in examples():
        try:out=trial(P,b,origin=O)
        except Reject as e:rejected[str(e)]+=1;continue
        for k,v in out.items():
            if k.startswith('max_'):S[k]=max(S[k],v)
            else:S[k]+=v
        S[kind]+=1
    print('excluded',dict(rejected))
    print('checked',dict(sorted(S.items())))
    assert S['graphs']+sum(rejected.values())==260
    for k in ('x_delayed','y_delayed','added','ordinary','merged','distinct_targets','mixed_sources','collinear','cocircular','lattice','random'):
        assert S[k]>0,k
    p=(-10,300000)
    bad=[p,(-5,100000),(-7,600000),(-1300000,200000),(10,300020)]
    V,A=trial(bad,attack=True)
    print('bypassing strip exclusion',A)
    assert sum(p in e[:2] for e in A)==4 and V['strip_ignored']
    print('PASS')

