"""Check the triangular-lattice theorems with Python's standard library only.
Axial (x,y) denotes (x+y/2,sqrt(3)*y/2). All computations are integral.
"""
from itertools import combinations, count, product
from collections import deque
from verify import verify, require, ROOT
import json, gzip

O = (0,0)
def norm2(p,q=O):
    x,y = p[0]-q[0],p[1]-q[1]
    return x*x+x*y+y*y

def ball(r):
    return {(x,y) for x in range(-r,r+1) for y in range(-r,r+1) if abs(x+y)<=r}

def pattern(p,axis,k):
    x,y = p
    u,v = [((1,-1),(1,0)),((1,0),(0,1)),((0,1),(-1,1))][axis]
    h = ([x,x+y,y][axis]+k)%4
    a = 1 if h in (0,2) else -1
    b = 1 if h in (0,3) else -1
    return {(x+a*u[0],y+a*u[1]),(x+a*v[0],y+a*v[1]),
            (x+b*(u[0]+v[0]),y+b*(u[1]+v[1]))}

def lattice_formula(task,points=None):
    if task=="finite":
        core = sites = set(points)
    elif task=="propagate":
        core,sites = ball(4),ball(5)
    elif task=="puncture":
        core,sites = ball(6)-{O},ball(7)-{O}
    else:
        raise ValueError(task)
    order = sorted(sites)
    ids = count(1)
    edges = { (p,q):next(ids) for p,q in combinations(order,2) if norm2(p,q) in (1,3) }
    def edge(p,q):
        return edges[min(p,q),max(p,q)]
    cnf = [None]
    for p in order:
        inc = [n for pair,n in edges.items() if p in pair]
        for f in combinations(inc,4):
            cnf.append([-z for z in f])
    demands = 0
    for p,q in combinations(sorted(core),2):
        if norm2(p,q)!=1:
            continue
        demands += 1
        options = [edge(p,q)]
        for z in order:
            if (norm2(p,z),norm2(z,q)) in ((1,1),(1,3),(3,1)):
                w = next(ids)
                cnf.extend([[-w,edge(p,z)],[-w,edge(z,q)]])
                options.append(w)
        cnf.append(options)
    if task=="propagate":
        # Forbid each of the twelve full star patterns on the central seven sites.
        for axis,k in product(range(3),range(4)):
            required = {edge(p,q) for p in ball(1) for q in pattern(p,axis,k)}
            cnf.append([-v for v in sorted(required)])
    if task=="puncture":
        # Require a forbidden phase at the probe site. Coordinates relative to the hole.
        p = (5,0)
        bad = []
        for axis,k in product(range(3),range(2)):
            w = next(ids)
            bad.append(w)
            for q in sorted(pattern(p,axis,k)):
                cnf.append([-w,edge(p,q)])
        cnf.append(bad)
    nvars = next(ids)-1
    print(f"{task}: {len(order)} sites, {demands} unit demands, "
          f"{len(edges)} edges, {nvars} variables, {len(cnf)-1} clauses")
    return cnf,nvars

def upper(data):
    pts = [tuple(p) for p in data["points"]]
    require(len(set(pts))==len(pts)==108)
    require(all(len(p)==2 and all(type(x) is int for x in p) for p in pts))
    n = len(pts)
    adj = [set() for p in pts]
    for i,j in data["unit_edges"]:
        require(0<=i<j<n and norm2(pts[i],pts[j])==1 and j not in adj[i])
        adj[i].add(j)
        adj[j].add(i)
    require(max(map(len,adj))<=3)
    tight = []
    for i in range(n):
        dist = {i:0}
        todo = deque([i])
        while todo:
            x = todo.popleft()
            for y in adj[x]:
                if y not in dist:
                    dist[y] = dist[x]+1
                    todo.append(y)
        require(len(dist)==n)
        for j in range(i+1,n):
            d2 = norm2(pts[i],pts[j])
            require(dist[j]**2<=9*d2)
            if dist[j]**2==9*d2:
                tight.append((i,j))
    require(tight)
    print(f"Upper graph: {len(data['unit_edges'])} unit edges, {n*(n-1)//2} pairs, "
          f"{len(tight)} tight pairs, first {tight[0]}.")
    return pts

if __name__=="__main__":
    data = json.loads((ROOT/"lattice.json").read_text(encoding="utf8"))
    pts = upper(data)
    for task in ["finite","propagate","puncture"]:
        clauses,variables = lattice_formula(task,pts)
        with gzip.open(ROOT/(task+".rup.gz"),"rt",encoding="ascii") as f:
            verify(clauses,variables,f)
    print("PASS. Exact optimum 3 on 108 sites. Propagation and puncture lemmas verified.")
