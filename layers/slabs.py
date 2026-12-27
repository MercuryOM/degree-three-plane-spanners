"""Exact rational construction in the coordinates satisfying (1). No external packages."""
from bisect import bisect_right,bisect_left
from fractions import Fraction as F
from itertools import pairwise
from collections import defaultdict, Counter

def norm2(P, i, j):
    return sum((a-b)**2 for a,b in zip(P[i],P[j]))

def blocks(P, labels, cuts=None):
    """Return edges and diagnostic trace. Labels only enter the choice of cuts."""
    n=len(P)
    x,y=map(list,zip(*P))
    assert n>=2 and len(set(x))==len(set(y))==n
    colors=sorted(set(labels))
    h=len(colors)
    levels=[sorted(y[i] for i in range(n) if labels[i]==c) for c in colors]
    X=lambda i:x[i]
    Y=lambda i:y[i]
    for c in colors:
        ids=sorted((i for i in range(n) if labels[i]==c),key=Y)
        assert all(abs(x[i]-x[j]) < y[j]-y[i] for i,j in pairwise(ids))
    eta=F(1,100000*h)
    stats=Counter()
    def pick(lo,hi,r):
        forbidden=[]
        start0,end0=lo-eta*r,hi+eta*r
        for ys in levels:
            for j in range(bisect_left(ys,start0),bisect_right(ys,end0)):
                b=ys[j]
                left=eta*(r if j==0 else min(r,8*(b-ys[j-1])))
                right=eta*(r if j+1==len(ys) else min(r,8*(ys[j+1]-b)))
                forbidden.append((b-right,b+left))
        start=lo
        # Aim near the middle, excluding all closed forbidden intervals.
        good=[]
        for a,b in sorted(forbidden):
            if a>=hi: break
            if start<a: good.append((start,a))
            start=max(start,b)
        if start<hi: good.append((start,hi))
        assert good
        u,v=max(good,key=lambda p:p[1]-p[0])
        c=(lo+hi)/2
        if not any(a<c<b for a,b in good):
            c=(u+v)/2
            stats['shifted']+=1
        assert lo<c<hi and c not in y
        if cuts is not None: cuts.append((lo,hi,c,r))
        return c
    def partition(a,b,r):
        m=-(-(4*(b-a))//(3*r))
        assert 3<=m<=6
        mid=[a+(b-a)*i/m for i in range(1,m)]
        marks=[a]+[pick(z-r/32,z+r/32,r) for z in mid]+[b]
        assert all(r/2<=d-c<=r for c,d in pairwise(marks))
        return marks

    root=frozenset(range(n))
    s=F(2*(max(x)-min(x)+max(y)-min(y)+1))
    origin=F(min(y)+max(y),2)-s/2
    rows=[(origin,origin+s,root)]
    previous={i:root for i in root}
    previous_halo={i:root for i in root}
    cells=[(root,s)]
    # Trace entry fields are kind, lower/left child, upper/right child, scale, seam.
    events=[]
    by_seam=defaultdict(list)
    candidates=defaultdict(list)
    guide={}
    depth=0
    while any(len(previous[i])>1 for i in root):
        r=s/4
        depth+=1
        old=set()
        new=[]
        for a,b,ids in rows:
            old.update((a,b))
            marks=partition(a,b,r)
            tmp=[set() for _ in marks[1:]]
            for i in ids:
                tmp[bisect_right(marks,y[i])-1].add(i)
            for c,d,t in zip(marks,marks[1:],tmp):
                new.append((c,d,frozenset(t)))
            for par in set(previous[i] for i in ids):
                rem=par
                for z,t in zip(marks[1:-1],tmp[:-1]):
                    left=rem & t
                    rem=rem-left
                    if left and rem:
                        by_seam[z].append(len(events))
                        events.append(('H',left,rem,r,z))
        # Keep both row neighbors of each nonempty row even if empty.
        # At an artificial truncation end the discarded rows are all empty.
        active={k for k,(_,_,t) in enumerate(new) if t}
        keep=sorted({j for k in active for j in (k-1,k,k+1) if 0<=j<len(new)})
        after={}
        halos={}
        seen=set()
        for k in sorted(active):
            if k in seen: continue
            a,b,_=new[k]
            pair=[k]
            if a in old and k>0 and new[k-1][1]==a: pair=[k-1,k]
            if b in old and k+1<len(new) and new[k+1][0]==b:
                assert len(pair)==1
                pair.append(k+1)
            seen.update(pair)
            lo=new[pair[0]][0]-2*r
            hi=new[pair[-1]][1]+2*r
            tmp=[]
            for i in sorted((i for i in root if lo<=y[i]<=hi),key=X):
                if not tmp or x[i]-x[tmp[-1][-1]]>8*r:
                    tmp.append([])
                tmp[-1].append(i)
            groups=list(map(frozenset,tmp))
            on=[]
            for j in pair:
                u,v,row=new[j]
                on.append([g & row for g in groups])
                for g,t in zip(groups,on[-1]):
                    assert x[max(g,key=X)]-x[min(g,key=X)]<=14*h*r
                    if not t: continue
                    cells.append((t,r))
                    for i in t:
                        assert g<=previous_halo[i] and t<=previous[i]
                        after[i]=t
                        halos[i]=g
                        for z in (u,v):
                            if z not in (origin,origin+cells[0][1]) and abs(y[i]-z)<=eta*r:
                                stats['near']+=1
                                assert any(l!=i and labels[l]==labels[i] and 0<abs(y[l]-z)<r/4 for l in t)
                for par in set(previous[i] for i in row):
                    rem=par & row
                    for t in on[-1]:
                        if not t or not (rem&t): continue
                        assert t<=rem
                        rem=rem-t
                        if rem:
                            assert min(map(X,rem))-max(map(X,t))>8*r
                            events.append(('V',t,rem,r,None))
            if len(pair)==2:
                seam=new[pair[0]][1]
                for g,A,B in zip(groups,*on):
                    if min(len(A),len(B))<2: continue
                    hits=[e for e in by_seam[seam] if A<=events[e][1] and B<=events[e][2]]
                    if len(hits)==1:
                        candidates[hits[0]].append((depth,A,B,g))
                    else:
                        assert not hits
                        # Across distinct H sources their projections cannot share
                        # a halo component from a common ancestral row.
                        raise AssertionError((depth,seam,g,A,B))
        assert len(after)==n
        previous,previous_halo=after,halos
        s=r
        rows=[new[j] for j in keep]
    assert len(events)==n-1
    edges=[]
    for e,(kind,A,B,r,c) in enumerate(events):
        if kind=='V':
            chosen=[(max(A,key=X),min(B,key=X))]
            stats['vertical_cuts']+=1
        elif not candidates[e]:
            chosen=[(max(A,key=Y),min(B,key=Y))]
            stats['plain']+=1
        else:
            chosen=[]
            kept=[]
            for d,L,R,g in reversed(candidates[e]):
                stats['candidates']+=1
                if any(l<=L and t<=R for l,t,_ in kept):
                    stats['superseded']+=1
                    continue
                assert all(max(map(X,g))<min(map(X,G)) or max(map(X,G))<min(map(X,g))
                           for _,_,G in kept)
                kept.append((L,R,g))
                chosen.append((max(L,key=Y),min(R,key=Y)))
                stats['deferred']+=1
            if len(chosen)>1: stats['multi']+=1
        edges.extend(chosen)
        guide[e]=chosen
    stats['depth']=depth
    return edges,events,cells,guide,stats
