"""Exploratory implementation of the ray construction.
Only Python's standard library. Use 'python -B trees.py' for the stress tests.
Tree planarity, collinearity, degree and path comparisons use integers.
For multiway templates the search objective uses floating point, so the tests
are diagnostics, not a substitute for the proof. Every actual output is audited.
"""
from itertools import product,combinations
from functools import lru_cache
from math import hypot,isqrt,sqrt
from random import Random
import json

def dot(p,q):return p[0]*q[0]+p[1]*q[1]
def sub(p,q):return p[0]-q[0],p[1]-q[1]
def norm2(p,q):v=sub(p,q);return dot(v,v)
def neg(p):return -p[0],-p[1]
def unit(p):
    h=hypot(*p)
    return p[0]/h,p[1]/h

class Group:
    def __init__(self,kids=(),point=None):
        self.kids=kids
        self.idx=point
        self.ids=[point] if not kids else [i for c in kids for i in c.ids]
        self.ref=None
        self.diam2=0
        self.mid2=None
    def measure(self,P):
        for c in self.kids:c.measure(P)
        self.ref=P[self.ids[0]]
        a,b=max(((self.ids[0],self.ids[0]),)+tuple(combinations(self.ids,2)),
                key=lambda ij:norm2(P[ij[0]],P[ij[1]]))
        self.diam2=norm2(P[a],P[b])
        self.mid2=P[a][0]+P[b][0],P[a][1]+P[b][1]

@lru_cache(None)
def options(m,k):
    # All labelled trees and assignments to the k labelled external rays.
    out=[]
    for seq in product(range(m),repeat=m-2):
        counts=[seq.count(i)+1 for i in range(m)]
        available=[3-d for d in counts]
        if min(available)<0:continue
        tree=[]
        for a in seq:
            b=counts.index(1)
            tree.append((b,a));counts[a]-=1;counts[b]-=1
        tree.append(tuple(i for i,d in enumerate(counts)if d))
        for slots in product(range(m),repeat=k):
            if all(slots.count(i)<=available[i] for i in range(m)):
                out.append((tree,slots))
    return out

def template(kids,ports,binary):
    m=len(kids)
    if binary:
        if m!=2:raise ValueError('nonbinary template')
        base=sub(kids[1].mid2,kids[0].mid2)
        # Order cosines by exact comparison of signs and squared fractions.
        from fractions import Fraction
        def coskey(i):
            v=ports[i][1];a=dot(v,base)
            return Fraction(a*abs(a),dot(v,v))
        order=sorted(range(len(ports)),key=coskey)
        l=sum(coskey(i)<=0 for i in order)
        l=max(len(ports)-2,min(l,2))
        return [(0,1)],[0 if i in order[:l] else 1 for i in range(len(ports))]
    # Eliminate the translation term before evaluating the objective.
    pp=[sub(c.ref,kids[0].ref)for c in kids]
    W=[[hypot(*sub(a,b)) for b in pp]for a in pp]
    R=[[dot(unit(d),p) for p in pp] for key,d in ports]
    def objective(opt):
        edges,slots=opt
        return sum(W[i][j] for i,j in edges)-sum(R[k][a] for k,a in enumerate(slots))
    return min(options(m,len(ports)),key=objective)

def construct(P,root,binary):
    root.measure(P)
    pairs=[]
    def visit(g,ports):
        if len(ports)>3:raise ValueError('overload')
        if not g.kids:
            for k,d in ports:pairs[k].append(g.idx)
            return
        if binary and any(49*c.diam2>g.diam2 for c in g.kids):raise ValueError('scale')
        edges,slots=template(g.kids,ports,binary)
        dispatch=[[]for _ in g.kids]
        for p,i in zip(ports,slots):dispatch[i].append(p)
        for i,j in edges:
            a,b=g.kids[i],g.kids[j]
            v=sub(b.mid2,a.mid2) if binary else sub(b.ref,a.ref)
            k=len(pairs);pairs.append([])
            dispatch[i].append((k,v));dispatch[j].append((k,neg(v)))
        for c,requests in zip(g.kids,dispatch):visit(c,requests)
    visit(root,[])
    return [tuple(e) for e in pairs]

def audit(P,E,binary):
    def require(b):
        if not b:raise ValueError('geometry or stretch test failed')
    n=len(P);require(len(set(P))==n and len(E)==n-1)
    A=[[]for _ in P];Q=10**13
    def orient(i,j,k):
        x,y=P[i];u,v=P[j];a,b=P[k]
        return (u-x)*(b-y)-(v-y)*(a-x)
    for i,j in E:
        q=norm2(P[i],P[j]);w=isqrt(q*Q*Q)+1
        A[i].append((j,w));A[j].append((i,w))
        for k in range(n):
            if k!=i and k!=j:
                require(orient(i,j,k)!=0 or norm2(P[i],P[k])+norm2(P[j],P[k])>q)
    for (i,j),(k,l) in combinations(E,2):
        require(orient(i,j,k)*orient(i,j,l)>=0 or orient(k,l,i)*orient(k,l,j)>=0)
    require(max(map(len,A))<=3)
    W=0
    for i in range(n):
        dist={i:0};todo=[i]
        for a in todo:
            for b,w in A[a]:
                if b not in dist:dist[b]=dist[a]+w;todo.append(b)
        require(len(dist)==n)
        for j in range(i):
            q=norm2(P[i],P[j]);r=dist[j]
            if binary:require(625*r*r<=2401*q*Q*Q)
            W=max(W,r/(isqrt(q*Q*Q)))
    return W

def make(rng,m,depth,F,style):
    P=[]
    def rec(x,y,h):
        if not h:
            P.append((x,y));return Group(point=len(P)-1)
        if m==2:
            dirs=[(1,0),(0,1),(4,3),(-3,4),(5,0),(3,-4),(0,-5)]
            a,b=rng.choice(dirs[2:] if style=='turn' else dirs[:1])
            pts=[(-a,-b),(a,b)]
        elif style=='line':pts=[(i,0)for i in range(m)]
        elif style=='thin':pts=[(0,0),(500,1),(1000,0),(350,700)][:m]
        else:
            pts=rng.sample([(i,j)for i in range(-4,5)for j in range(-4,5)],m)
        if style=='thin':
            if rng.randrange(2):pts=[(j,i)for i,j in pts]
            if rng.randrange(2):pts=[(-i,j)for i,j in pts]
        scale=F**(h-1)
        return Group([rec(x+i*scale,y+j*scale,h-1)for i,j in pts])
    g=rec(0,0,depth)
    return P,g
if __name__=='__main__':
    rng=Random(881717)
    for m,dep,step,style,rep in [(2,8,9,'turn',7),(2,8,8,'line',1),
                              (3,4,300,'any',10),(4,3,300,'any',20),(4,3,30000,'thin',8),
                              (4,3,60,'line',1)]:
        W=0
        for _ in range(rep):
            P,g=make(rng,m,dep,step,style)
            E=construct(P,g,m==2)
            W=max(W,audit(P,E,m==2))
        print(m,dep,step,style,rep,len(P),W,flush=True)
