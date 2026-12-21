"""Theorem H. Exact integer/rational angular cuts. No third-party modules.
Input is a JSON array of distinct integer coordinate pairs. Zero-based labels.
python -B angle.py input.json output.json  /  python -B angle.py for tests.
"""
from itertools import combinations
from fractions import Fraction
from math import isqrt,gcd
from random import Random
from pathlib import Path
import json,sys

def sub(p,q):return (p[0]-q[0],p[1]-q[1])
def dot(a,b):return a[0]*b[0]+a[1]*b[1]
def det(a,b):return a[0]*b[1]-a[1]*b[0]
def sq(p,q):a=sub(p,q);return dot(a,a)
def rot(v,sign):
    x,y=v
    a,b=x-sign*y,y+sign*x
    g=gcd(a,b)
    return a//g,b//g
def require(ok,msg):
    if not ok:raise ValueError(msg)
def tree(P):
    n=len(P);require(n>0 and len(set(P))==n and all(type(x)is int for p in P for x in p),'input')
    t=0
    while True:
        v=(1,t)
        for _ in range(4):
            if len({dot(v,p) for p in P})<n:break
            v=rot(v,1)
        else:break
        t+=1
    front=[(list(range(n)),(1,t),None)];E=[];root=None
    while front:
        A,u,parent=front.pop()
        p=min(A,key=lambda i:dot(u,P[i]))
        if parent is not None:E.append((parent,p))
        else:root=p
        slopes={}
        for i in A:
            if i==p:continue
            w=sub(P[i],P[p])
            require(dot(u,w)>0,'nonpositive forward projection')
            slopes[i]=Fraction(det(u,w),dot(u,w))
        window=Fraction(1,6)
        ticks=sorted({-window,window}|{s for s in slopes.values()if -window<s<window})
        a,b=max(zip(ticks,ticks[1:]),key=lambda ab:ab[1]-ab[0])
        cut=(a+b)/2
        for side in (-1,1):
            part=[i for i,f in slopes.items() if (f-cut)*side>0]
            if part:front.append((part,rot(u,side),p))
    return root,E

def audit(P,root,E):
    n=len(P);A=[[]for p in P];Q=10**14
    ancestors=[set()for p in P];K=32*4*12**4
    def orient(i,j,k):return det(sub(P[j],P[i]),sub(P[k],P[i]))
    for i,j in E:
        ancestors[j]=ancestors[i]|{i}
        d=sq(P[i],P[j]);w=isqrt(d*Q*Q)+1
        A[i].append((j,w));A[j].append((i,w))
        for k in range(n):
            if k!=i and k!=j:
                require(orient(i,j,k)!=0 or sq(P[i],P[k])+sq(P[k],P[j])>d,'pierced vertex')
    require(len(E)==n-1 and max(map(len,A))<=3,'tree degrees')
    for (i,j),(v,w) in combinations(E,2):
        require(orient(i,j,v)*orient(i,j,w)>=0 or orient(v,w,i)*orient(v,w,j)>=0,'crossing')
    local=full=0
    for i in range(n):
        D={i:0};todo=[i]
        for k in todo:
            for j,w in A[k]:
                if j not in D:D[j]=D[k]+w;todo.append(j)
        require(len(D)==n,'disconnected')
        for j in range(i):
            d=sq(P[i],P[j])*Q*Q;ratio=D[j]/isqrt(d)
            require(D[j]**2<=(9*n*K)**2*d,'global bound')
            if j in ancestors[i] or i in ancestors[j]:
                require(D[j]**2<=K*K*d,'ancestral bound')
                local=max(local,ratio)
            full=max(full,ratio)
    return local,full

def examples():
    rng=Random(8020)
    for _ in range(30):
        yield rng.sample([(i,j)for i in range(-20,21)for j in range(-15,16)],60)
    yield [(i,3*i-8) for i in range(128)]
    yield [(i,j)for i in range(15)for j in range(13)]
    for d in (1,2,7,40):
        yield [(i,(-1)**i*10**d) for i in range(84)]
        yield [(i*10**d,j*10**d+v)for i in range(4)for j in range(5)for v in (0,1,2)]
        yield [(i,2**(d*(i%17)))for i in range(52)]

if __name__=='__main__':
    if len(sys.argv)>1:
        P=list(map(tuple,json.loads(Path(sys.argv[1]).read_text(encoding='utf8'))))
        root,E=tree(P);bounds=audit(P,root,E)
        Path(sys.argv[2]).write_text(json.dumps(dict(root=root,edges=E,points=P,samples=bounds)),encoding='utf8')
    else:
        cases=pairs=0;local=full=0
        for P in examples():
            r,E=tree(P);a,b=audit(P,r,E)
            local=max(local,a);full=max(full,b);cases+=1;pairs+=len(P)*(len(P)-1)//2
        print(cases,'sets',pairs,'pairs. Maximal numerical upper estimates',local,full)

