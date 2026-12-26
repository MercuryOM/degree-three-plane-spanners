"""Integer example of the comparison construction in 06; no numerical tolerance."""
from stress import sq,cross,Counter,combinations,product,heappush,heappop,isqrt,Random
if not __debug__:raise SystemExit('need assertions')
def dot(p,n):return p[0]*n[0]+p[1]*n[1]
def neg(p):return -p[0],-p[1]
def add(p,q):return p[0]+q[0],p[1]+q[1]
def mul(x,p):return x*p[0],x*p[1]
def norm(p):return dot(p,p)
def perpendicular(p):return -p[1],p[0]
def unique(P,u):return len({dot(p,u) for p in P})==len(P)
def extreme(P,u):
    assert unique(P,u)
    return max(P,key=lambda p:dot(p,u))
def leaf(P,T,E,S):
    bags={p:[] for p in P}
    for n in T:bags[extreme(P,n)].append(n)
    assert max(map(len,bags.values()))<=2
    for p,bag in bags.items():
        if len(bag)<2:continue
        u,v=bag
        W=[q for q in P if q!=p];L=[n for n in T if n not in bag]
        for i in range(1,20):
            z=add(mul(i,u),mul(i+1,v))
            if unique(W,z) and all(dot(z,perpendicular(d))!=0 for d in L):break
        else:raise AssertionError('no support')
        E.append((p,extreme(W,z)));S['double']+=1
        leaf(W,L+[z],E,S)
        return

    for i in range(-100,101):
        for d in ((100,i),(i,100)):
            if all(10000*(dot(p,d)-dot(q,d))**2>=norm(d)*sq(p,q) for p,q in combinations(P,2)):
                X=sorted(P,key=lambda p:dot(p,d))
                E.extend(zip(X,X[1:]));return
    raise AssertionError('no chain')
def run(seed):
    rng=Random(seed);S=Counter()
    K=20000;B=3;t=500;s=K*t;l=10000*s;a=l*10**7
    P=[];G={};T={};E=[]
    for i,j in product(range(B),repeat=2):
        x=(2*i+1)*a//2+rng.randrange(-a//20,a//20)
        y=(2*j+1)*a//2+rng.randrange(-a//20,a//20)
        W=[(-l,0)]+[(v*t//100,(2*h-5)*s//2) for h,v in enumerate((50,40,0,10,45,55))]
        W.extend([(2*t,-s//2+t//10),(21*t//10,s//2-t//10)])
        h=rng.randrange(-90,91)
        c=10000-h*h;d=200*h
        X=[(x+c*u-d*v,y+d*u+c*v) for u,v in W]
        G[i,j]=X;P+=X;T[i,j]=[]
    for tilt in range(1,100):
        r=(1000000,tilt);u=perpendicular(r)
        if all(unique(W,n) for W in G.values() for n in (r,u,add(r,u),add(neg(r),u))):break
    for (i,j),W in G.items():
        for (h,k),n in [((i+1,j),r),((i,j+1),u)]:
            if (h,k) in G:
                T[i,j].append(n);T[h,k].append(neg(n))
                E.append((extreme(W,n),extreme(G[h,k],neg(n))))
        if i in (0,B-1) and j in (0,B-1):
            n=add((r if i else neg(r)),(u if j else neg(u)))
            P.append((B*a if i else 0,B*a if j else 0))
            E.append((P[-1],extreme(W,n)));T[i,j].append(n)
    for z,W in G.items():leaf(W,T[z],E,S)
    assert len(P)==len(set(P)) and len(E)==len(set(map(frozenset,E)))
    deg=Counter(p for e in E for p in e)
    assert max(deg.values())<=3
    D={p:{} for p in P}
    for p,q in E:
        for v in P:
            if v not in (p,q) and cross(p,q,v)==0:
                assert sq(v,p)+sq(v,q)>sq(p,q)
        D[p][q]=D[q][p]=isqrt(10**8*sq(p,q)-1)+1
    for (p,q),(v,w) in combinations(E,2):
        assert cross(p,q,v)*cross(p,q,w)>=0 or cross(v,w,p)*cross(v,w,q)>=0
    for p in P:
        M={p:0};Q=[(0,p)]
        while Q:
            c,x=heappop(Q)
            if M[x]!=c:continue
            for y,w in D[x].items():
                if y not in M or M[y]>c+w:M[y]=c+w;heappush(Q,(c+w,y))
        assert len(M)==len(P)
        for q in P:
            if q==p:continue
            S['ordered']+=1
            m=isqrt((M[q]**2-1)//(10**8*sq(p,q)))+1
            S['max_bound']=max(S['max_bound'],m)
    S['graphs']=1
    return S
if __name__=='__main__':
    S=Counter()
    for i in range(16):
        V=run(i)
        for k,v in V.items():S[k]=max(S[k],v) if k=='max_bound' else S[k]+v
    assert S['double']>0
    print('comparison graphs',dict(S))
    print('PASS')

