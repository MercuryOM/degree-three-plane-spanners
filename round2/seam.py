"""Local stress test of the one-junction construction in Theorem B.
It deliberately puts all inputs in the common projection block, and does
not build the global quadtree. Only Python 3 standard library is used.
"""
from collections import Counter
from itertools import combinations
from heapq import heappop,heappush
from math import isqrt
from random import Random

H=10**12
D=10**18
L=1000
trials=(-10**7,0,10**7)
levels=(0,H//2,H)

def require(ok,msg):
    if not ok:raise AssertionError(msg)
def exercise(P):
    n=len(P);allids=range(n);C=Counter()
    require(len(set(P))==n,'duplicate')
    x=[p[0]for p in P];y=[p[1] for p in P]
    xx=[D*x[i]+y[i] for i in allids]
    require(len(set(xx))==n,'tied projection')
    def ds(i,j):return (x[i]-x[j])**2+(y[i]-y[j])**2
    def ori(a,b,c):
        return (x[b]-x[a])*(y[c]-y[a])-(x[c]-x[a])*(y[b]-y[a])
    def inside(a,c,b):
        return a!=c and b!=c and ori(a,c,b)==0 and ds(a,c)+ds(c,b)<ds(a,b)
    def hit(i,j,a,b):
        if ori(i,j,a)*ori(i,j,b)<0 and ori(a,b,i)*ori(a,b,j)<0:return True
        return inside(i,a,j) or inside(i,b,j) or inside(a,i,b) or inside(a,j,b)
    demands=sorted((ds(a,b),a,b) for a,b in combinations(allids,2)if ds(a,b)<=L*L)
    C['demands']=len(demands)
    mid=sorted((i for i in allids if 0<y[i]<H),key=xx.__getitem__)
    color=lambda i: y[i]>H//2
    choices=[];pivot=None
    for t in trials:
        zone=[i for i in mid if abs(xx[i]-D*t)<=100*L*D]
        if len(set(map(color,zone)))<2:
            cut=D*t;singlezone=zone;C['simple']=1;break
        p,q=next((a,b)for a,b in zip(zone,zone[1:])if color(a)!=color(b))
        lvl=min([0,H],key=lambda a:abs(y[p]-a))
        tag=None
        if abs(y[p]-lvl)<10*L and any((y[a]-lvl)*(y[b]-lvl)<0
              and max(abs(x[a]-x[p]),abs(x[b]-x[p]))<=20*L for d,a,b in demands):
            tag=lvl
        choices.append((p,q,tag))
    else:
        best=next((z for z in choices if z[2] is None),None)
        if not best:
            best=next(u for u,v in combinations(choices,2) if u[2]==v[2])
            C['reserved']=1
        p,q,_=best;cut=xx[p];pivot=p;C['fork']=1
    father=[i for i in mid if xx[i]<=cut]
    kids=[[i for i in mid if xx[i]>cut and color(i)==j]for j in (0,1)]
    low=sorted([i for i in allids if y[i]<0],key=lambda i:2*D*x[i]-y[i])
    up=sorted([i for i in allids if y[i]>H],key=lambda i:D*x[i]-y[i])
    chains=[]
    for row in [father,*kids,low,up]:chains.extend(zip(row,row[1:]))
    if pivot is None:
        for child in kids:
            if father and child and father[-1] in singlezone and child[0] in singlezone:
                chains.append((father[-1],child[0]))
    else:
        for child in kids:
            if child:chains.append((pivot,child[0]))
    def level(i,j):
        if y[i]<0<y[j]:return 0
        if y[i]<H<y[j]:return H
        if y[i]<H//2<y[j] and min(xx[i],xx[j])>cut:return H//2
        return None
    def visible(i,j,s):
        # Find the next blocking vertex using an integer predicate.
        while True:
            require(y[i]<s<y[j],'wrong shore')
            if s==H//2:require(min(xx[i],xx[j])>cut,'internal bridge exited')
            blocker=next(((a,b)for a,b in chains if hit(i,j,a,b)),None)
            if blocker is None:
                w=next((k for k in allids if inside(i,k,j)),None)
                if w is None:return i,j
                blocker=[w]
            C['visibility_moves']+=1
            for k in blocker:
                if not y[i]<y[k]<y[j]:continue
                a,b=(k,j) if y[k]<s else (i,k)
                if s==H//2:
                    if not min(xx[i],xx[j])<=xx[k]<=max(xx[i],xx[j]):continue
                else:
                    delta=y[j]-y[i]-(y[b]-y[a])
                    if not D*min(x[i],x[j])-delta<=D*x[k]<=D*max(x[i],x[j])+delta:continue
                i,j=a,b;break
            else:raise AssertionError('support-line replacement failed')
    bridges=[]
    for d,i,j in demands:
        if y[i]>y[j]:i,j=j,i
        s=level(i,j)
        if s is None:continue
        a,b=visible(i,j,s)
        require(ds(a,b)<=4*d,'bridge too long')
        if any({a,b}&{u,v} or hit(a,b,u,v) for u,v in bridges):continue
        bridges.append((a,b))
    C['bridges']=len(bridges)
    if pivot is not None and any(pivot in b for b in bridges):
        r=kids[int(color(pivot))][0]
        require(xx[r]-xx[pivot]>H//4,'no projection gap')
        chains.remove((pivot,r));C['bypass']=1
    E=chains+bridges
    A=[[]for p in P];Q=10**9
    for i,j in E:
        for k in allids:require(not inside(i,k,j),'site in open edge')
        w=isqrt(ds(i,j)*Q*Q)+1
        A[i].append((j,w));A[j].append((i,w))
    require(max(map(len,A))<=3,'overload')
    for (i,j),(a,b) in combinations(E,2):
        require(not hit(i,j,a,b),'crossing')
    for d,i,j in demands:
        dist={i:0};heap=[(0,i)]
        while heap:
            w,k=heappop(heap)
            if k==j:break
            if dist[k]!=w:continue
            for v,z in A[k]:
                if v not in dist or w+z<dist[v]:
                    dist[v]=w+z;heappush(heap,(w+z,v))
        require(j in dist,'missing path')
        bound=(10**7*(n+1)*100*(n+1)**2*10**15*(n+1))
        require(dist[j]**2<=d*(Q*bound)**2,'stretch')
        if dist[j]>10**6*isqrt(d*Q*Q):C['large_detour']+=1
    return C

def example(seed,mode):
    rng=Random(seed);P=[]
    def add(p):
        if p not in P and p[1] not in levels:P.append(p)
    for z,t in enumerate(trials):
        if mode in ('blocked','alternating'):
            flip=mode=='alternating' and z%2
            def Y(w):return H-w if flip else w
            add((t-11,Y(57)));add((t-11,Y(-71)))
            add((t+100,Y(H-11)));add((t+200,Y(220)))
            add((t+501,Y(60)))
        elif mode=='single' and z==0:
            for _ in range(14):add((t+rng.randint(-200,200),rng.randint(-400,400)))
        else:
            for h in levels:
                for _ in range(8):
                    add((t+rng.randint(-1300,1300),h+rng.randint(-850,850)))
    for z in [-4,-3,3,4]:
        h=rng.choice(levels)
        for _ in range(14):
            add((z*10**7+rng.randrange(-9,10),h+rng.randint(-1080,1080)))
    return P

if __name__=='__main__':
    for mode in ['blocked','alternating','single','random']:
        c=Counter()
        for i in range(24):c.update(exercise(example(717+i,mode)))
        print(mode,dict(c))

