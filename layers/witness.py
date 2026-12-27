"""Find and enclose the extremal distance of the observed bad pair (integer weights)."""
from verify import cases,blocks,norm2,isqrt,heappush,heappop
import json

def paths(g,i,sign):
    pq=[(0,i,i)]
    n=len(g)
    ds=[None]*n
    par=[None]*n
    while pq:
        d,u,p=heappop(pq)
        if ds[u] is not None: continue
        ds[u]=d
        par[u]=p
        for v,w in g[u]:
            if ds[v] is None: heappush(pq,(d+w+sign,v,u))
    return ds,par

def look(P,lab,threshold):
    E,events,cells,guide,c=blocks(P,lab)
    n=len(P)
    g=[[] for _ in P]
    for u,v in E:
        w=isqrt(10**12*norm2(P,u,v)-1)+1
        g[u].append((v,w))
        g[v].append((u,w))
    for i in range(1,n):
        ds,pa=paths(g,i,0)
        for j in range(i):
            d=norm2(P,i,j)
            if ds[j]**2>(threshold-1)**2*10**6*d:
                dl,_=paths(g,i,-1)
                path=[j]
                while path[-1]!=i: path.append(pa[path[-1]])
                e=next(e for e,(_,A,B,_,_) in enumerate(events)
                       if i in A and j in B or j in A and i in B)
                return dict(pair=[i,j],n=n,labels=[lab[i],lab[j]],direct_squared=d,
                        lower_length_scaled=dl[j],upper_length_scaled=ds[j],
                        lower_milli=isqrt(dl[j]**2//(10**6*d)),
                        upper_milli=isqrt((ds[j]**2-1)//(10**6*d))+1,
                        source=events[e][0],source_scale=str(events[e][3]),
                        bridges=guide[e],path=path,points=[P[u] for u in path])
if __name__=='__main__':
    target=json.load(open('checks.json',encoding='utf-8-sig'))['max_stretch_ceiling_in_thousandths']
    for k,(name,P,lab) in enumerate(cases()):
        w=look(P,lab,target)
        if w:
            w.update(case=k,kind=name)
            assert w['upper_milli']==target
            print(json.dumps(w,indent=2))
            break
    else:
        raise AssertionError("no instance reached the recorded bound")
