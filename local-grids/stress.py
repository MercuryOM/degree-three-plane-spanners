"""Integer stress checks of the local aligned mesh, the bridges and routes.
Not a simulation of the position distribution. Python >=3.10, no dependencies."""
from collections import Counter,defaultdict
from itertools import combinations, product
from random import Random
from math import isqrt
from heapq import heappop,heappush
if not __debug__:raise SystemExit('need assertions')
def sq(p,q):return sum((x-y)**2 for x,y in zip(p,q))
def cross(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def contains(I,J):return I[0]<=J[0] and J[1]<=I[1]
def meet(I,J):return max(I[0],J[0])<min(I[1],J[1])
def side(C,D):
    for d in (0,1):
        if (C[d][0]==D[d][1] or D[d][0]==C[d][1]) and meet(C[1-d],D[1-d]):return d
    return None
def face(box,p):return all(a<x<c for (a,c),x in zip(box,p))
def intervals(xs):return list(zip(xs,xs[1:]))
def boxof(G,p):
    return tuple(next((a,c) for a,c in intervals(T) if a<p[d]<c) for d,T in enumerate(G))
def bbox(G):return tuple((X[0],X[-1]) for X in G)
def main_trial(points,b,seed,den=16,J=8,trace=None):
    P=[tuple(3*x for x in p) for p in points]
    assert all(len({p[d] for p in P})==len(P) for d in (0,1))
    rng=Random(seed)
    S=Counter();R=[6*b**(J-i) for i in range(J+1)]
    root=((1-R[0]//2,1+R[0]//2),)*2
    assert all(face(root,p) for p in P)
    levels=[{root:P}];where=[{p:root for p in P}]
    data={};mid={}
    # Parent cells with no sites are not stored. Copy cuts only across
    # boundaries shared by two occupied parents.
    for j in range(J):
        A=levels[j];r=R[j+1];spec={}
        for C,V in A.items():
            cuts=[]
            for d,(a,c) in enumerate(C):
                # half-step phases guarantee exact min/max lengths even after copying
                assert (c-a)%r==0
                phase=rng.randrange(2) if j else 0
                if j==1 and d==1 and C[0][0]==1:phase=1
                if j==1 and d==1 and C[0][1]==1:phase=0
                cuts.append(tuple([a]+list(range(a+(r//2 if phase else r),c,r))+[c]))
            spec[C]=(tuple(cuts),defaultdict(set))
        for C,D in combinations(A,2):
            d=side(C,D)
            if d is None:continue
            f=1-d
            for U,V in ((C,D),(D,C)):
                G,copy=spec[U]
                c=U[d][int(U[d][1]==V[d][0])]
                I=intervals(G[d])[-1 if c==U[d][1] else 0]
                for z in spec[V][0][f]:
                    if U[f][0]<z<U[f][1] and z not in G[f]:
                        T=next(F for F in intervals(G[f]) if F[0]<z<F[1])
                        H=(I,T) if d==0 else (T,I)
                        copy[H,f].add(z)
        B=defaultdict(list);loc={}
        for C,V in A.items():
            G,copy=spec[C];ex={}
            counts=Counter()
            for p in V:
                H=boxof(G,p);mid[j,p]=H
                if H not in ex:
                    ex[H]=tuple(tuple(sorted({*H[d],*copy[H,d]})) for d in (0,1))
                    S['cells_with_copy']+=int(ex[H]!=tuple(H))
                    S['double_copy']+=int(all(len(Z)>2 for Z in ex[H]))
                F=boxof(ex[H],p)
                assert all(r<=2*(u-l)<=2*r for l,u in F)
                B[F].append(p);loc[p]=F;counts[H]+=1
            data[j,C]=(G,ex)
        for C,D in combinations(B,2):
            d=side(C,D)
            if d is None:continue
            par1=where[j][B[C][0]];par2=where[j][B[D][0]]
            if par1!=par2:
                assert C[1-d]==D[1-d]
                S['aligned_old_walls']+=1
            elif C[1-d]!=D[1-d]:S['new_unmatched']+=1
        levels.append(dict(B));where.append(loc)
    assert all(len(V)==1 for V in levels[-1].values())
    # all nonempty full side matches
    cand=[]
    for k in range(J,0,-1):
        for C,D in combinations(levels[k],2):
            d=side(C,D)
            if d is None or C[1-d]!=D[1-d]:continue
            if C[d]>D[d]:C,D=D,C
            A=levels[k][C];B=levels[k][D];c=C[d][1]
            rich=min(len(A),len(B))>=2
            near=max(c-max(p[d] for p in A),min(p[d] for p in B)-c)*den<=R[k]
            if rich or near:cand.append((k,C,D,d,rich,near))
    E=[];first={};used=0

    def emit(A,B,d,j,k,kind):
        p=max(A,key=lambda p:p[d]);q=min(B,key=lambda p:p[d])
        assert p[d]<q[d]
        E.append((p,q,d,j,k,kind))
        S[kind]+=1
    def cut(V,box,d,c,regroup=None):
        nonlocal used
        f=1-d
        L=[p for p in V if p[d]<c];U=[p for p in V if p[d]>c]
        if not L or not U:return
        if min(len(L),len(U))==1:
            a,h=box[f]
            if (max(p[f] for p in V)-a)*den<=R[j+1] or (h-min(p[f] for p in V))*den<=R[j+1]:
                S['strip']+=1
        for p,q in product(L,U):
            key=frozenset((p,q))
            assert key not in first
            first[key]=(j,d,c)
        done=[]
        for k,C,D,d0,rich,near in cand:
            if d0!=d or k<=j or C[d][1]!=c or not contains(box[f],C[f]):continue
            A=levels[k][C];B=levels[k][D]
            assert all(p in L for p in A) and all(q in U for q in B)
            used+=1
            if any(contains(C[f],I) for I in done):
                S['skipped']+=1;continue
            assert all(not meet(C[f],I) for I in done)
            emit(A,B,d,j,k,'contact')
            S['rich_not_near']+=int(rich and not near)
            S['singleton_contact']+=int(not rich)
            S['copy_contact']+=int(mid[k-1,A[0]]!=C or mid[k-1,B[0]]!=D)
            done.append(C[f])
        if regroup and len(regroup)>1:
            if done:S['mixed']+=1
            for I in regroup:
                if any(contains(I,H) for H in done):continue
                A=[p for p in L if I[0]<p[f]<I[1]]
                B=[p for p in U if I[0]<p[f]<I[1]]
                assert min(len(A),len(B))>=2
                emit(A,B,d,j,j,'extra')
        elif not done:emit(L,U,d,j,j,'ordinary')
    def partition(V,G,d,ys):
        rest=V;lo=ys[0];groups=[]
        for z in ys[1:-1]:
            box=list(bbox(G));box[d]=(lo,ys[-1])
            cut(rest,box,d,z)
            groups.append([p for p in rest if p[d]<z])
            rest=[p for p in rest if p[d]>z];lo=z
        return groups+[rest]
    def peel(V,G):
        if len(V)<2:return
        X,Y=G;start=len(E)
        if len(X)==2:partition(V,G,1,Y)
        else:
            A=[p for p in V if p[0]<X[1]];B=[p for p in V if p[0]>X[1]]
            z=[Y[0]];l=h=0
            for I in intervals(Y):
                l+=sum(I[0]<p[1]<I[1] for p in A)
                h+=sum(I[0]<p[1]<I[1] for p in B)
                if min(l,h)>=2:z.append(I[1]);l=h=0
            if len(z)==1:z.append(Y[-1])
            else:z[-1]=Y[-1]
            cut(V,bbox(G),0,X[1],intervals(z))
            aa=partition(A,(X[:2],Y),1,z)
            bb=partition(B,(X[1:],Y),1,z)
            for L,U,(lo,hi) in zip(aa,bb,intervals(z)):
                y=tuple(v for v in Y if lo<=v<=hi)
                partition(L,(X[:2],y),1,y)
                peel(U,(X[1:],y))
        # exact distance in the actual quotient for every recursive entry
        H={mid[j,p]:set() for p in V}
        for p,q,*_ in E[start:]:
            F,T=mid[j,p],mid[j,q]
            H[F].add(T);H[T].add(F)
        xmin=min(F[0] for F in H)
        for F in H:
            if F[0]!=xmin:continue
            D={F:1};Q=[F]
            for x in Q:
                for y in H[x]:
                    if y not in D:D[y]=D[x]+1;Q.append(y)
            assert len(D)==len(H)
            assert max(D.values())<=len({F[1] for F in H})+3*(len(X)-1)
            S['entries']+=1
    for j in range(J):
        for C,V in levels[j].items():
            if len(V)<2:continue
            G,ex=data[j,C];start=len(E)
            peel(V,G)
            for H,Q in ex.items():
                W=[p for p in V if mid[j,p]==H]
                if len(W)<2:continue
                for I,U in zip(intervals(Q[0]),partition(W,Q,0,Q[0])):
                    partition(U,(I,Q[1]),1,Q[1])
            H={where[j+1][p]:{} for p in V}
            for p,q,*_ in E[start:]:
                F,T=where[j+1][p],where[j+1][q]
                assert F!=T
                H[F][T]=(p,q);H[T][F]=(q,p)
            D=[next(iter(H))];done=set(D)
            for x in D:
                for y in H[x]:
                    if y not in done:done.add(y);D.append(y)
            assert len(D)==len(H)

    assert used==len(cand) and len(first)==len(P)*(len(P)-1)//2
    for k,C,D,d,rich,near in cand:
        A=levels[k][C];B=levels[k][D]
        assert any(p in A and q in B for p,q,*_ in E)
    graph={p:{} for p in P};labels=defaultdict(set)
    for p,q,d,j,k,typ in E:
        assert first[frozenset((p,q))][:2]==(j,d)
        assert q not in graph[p]
        for x,y,u in ((p,q,1),(q,p,-1)):
            graph[x][y]=isqrt(10**8*sq(p,q)-1)+1
            assert (d,u) not in labels[x];labels[x].add((d,u))
        for t in P:
            if t!=p and t!=q and cross(p,q,t)==0:assert (t[0]-p[0])*(t[0]-q[0])>0
    for (p,q,*_),(x,y,*_) in combinations(E,2):
        assert cross(p,q,x)*cross(p,q,y)>=0 or cross(x,y,p)*cross(x,y,q)>=0
    assert max(map(len,graph.values()))<=4
    if max(map(len,graph.values()))==4:
        assert S['strip'];S['degree4']=1
    if not S['strip']:S['strip_free']=1
    S['graphs']=1;S['edges']=len(E)
    # Test the exact side or corner route whenever the scale permits.
    for p,q in combinations(P,2):
        j,d,c=first[frozenset((p,q))]
        for k in range(j+2,J):
            if den**2*sq(p,q)>=R[k+1]**2:break
            C=where[k][p];D=where[k][q]
            assert C[d][1]==c==D[d][0] or C[d][0]==c==D[d][1]
            if side(C,D) is not None:
                assert C[1-d]==D[1-d]
                assert any(y in graph[x] for x in levels[k][C] for y in levels[k][D])
                S['side_pairs']+=1;continue
            assert C[1-d][1]==D[1-d][0] or D[1-d][1]==C[1-d][0]
            X=where[k+1][p];Y=where[k+1][q]
            corner=tuple(max(C[a][0],D[a][0]) for a in (0,1))
            H=[F for F in levels[k+1] if all(corner[i] in F[i] for i in (0,1))]
            if len(H)!=4 or min(len(levels[k+1][F]) for F in H)<2:
                S['corner_reject']+=1;continue
            for U,V in combinations(H,2):
                if side(U,V) is None:continue
                assert any(y in graph[x] for x in levels[k+1][U] for y in levels[k+1][V])
            assert X in H and Y in H
            S['corner_relay']+=1
            if any(mid[k-1,p][i]!=C[i] or mid[k-1,q][i]!=D[i] for i in (0,1)):S['corner_after_copy']+=1
    if not S['degree4']:
        for p in P:
            D={p:0};Q=[(0,p)]
            while Q:
                dist,x=heappop(Q)
                if dist!=D[x]:continue
                for y,w in graph[x].items():
                    if y not in D or D[y]>dist+w:
                        D[y]=dist+w;heappush(Q,(D[y],y))
            assert len(D)==len(P)
            for q in P:
                if q==p:continue
                t=1+isqrt((D[q]**2-1)//(10**8*sq(p,q)))
                S['max_ratio_bound']=max(S['max_ratio_bound'],t)
                S['ordered']+=1
    if trace is not None:
        trace.extend((tuple(x//3 for x in p),tuple(x//3 for x in q),d,j,k,typ) for p,q,d,j,k,typ in E)
    return S
def tests():
    rng=Random(112000)
    for i in range(60):
        m=rng.randrange(18,60)
        P=list(zip(rng.sample(range(-1400000,1400000),m),rng.sample(range(-1400000,1400000),m)))
        yield P,i
    for i in range(20):
        P=[]
        for x,y in product(range(-5,6),repeat=2):
            P.append((x*60173-y*772,y*60173+x*772))
        yield P,i
    for i in range(12):
        P=[(j*21372,j*51369) for j in range(-21,22)]
        yield P,i
        Z=[(x,y) for x in range(-65,66) for y in range(-65,66) if x*x+y*y==65**2]
        yield [(x*19327-y*717,y*19327+x*717) for x,y in Z],i
    for i in range(25):
        # New mismatch at y=R_2/2 between the two sides of the old seam x=0.
        v=8**6
        P=[(-16,v-25),(-22,v-32),(26,v-15),(36,v-12),(-12,v+16),(-36,v+18),(10,v+23),(15,v+24)]
        if i%5==0:P=P[:5]+P[6:]
        P.extend(zip(rng.sample(range(60000,1400000),25),rng.sample(range(-1400000,1400000),25)))
        yield P,i
if __name__=='__main__':
    S=Counter()
    for P,i in tests():
        U=main_trial(P,8,i)
        for k,v in U.items():S[k]=max(S[k],v) if k.startswith('max') else S[k]+v
    print(dict(sorted(S.items())))
    assert all(S[k]>0 for k in ('new_unmatched','cells_with_copy','corner_relay','corner_after_copy','corner_reject','singleton_contact','rich_not_near','extra','mixed','copy_contact','strip_free'))
    print('PASS')


