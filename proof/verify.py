"""Self-contained integer certificate checker. Requires only Python 3.9+."""
from pathlib import Path
from itertools import combinations
from math import isqrt
import json, sys, gzip
ROOT = Path(__file__).resolve().parent

def require(ok):
    if not ok:
        raise ValueError("invalid witness or proof")

def formula(instance):
    points = [tuple(p) for p in instance["points"]]
    a, b = instance["threshold"]
    cutoff = instance["cutoff"]
    require(all(type(x) is int for p in points for x in p))
    require(all(len(p)==2 for p in points) and len(set(points))==len(points)>1)
    require(all(type(x) is int and x>0 for x in (a,b,cutoff)))
    n = len(points)
    vertices = range(n)
    Q = 10**10
    sq = [[(x-u)**2 + (y-v)**2 for u,v in points] for x,y in points]
    low = [[isqrt(Q*Q*d) for d in row] for row in sq]
    # If length / distance <= a/b then b * sum(low) <= a * (low_direct+1).
    # Only use a subset of the demands, but allow every vertex as an intermediate.
    def routes(prefix, budget):
        i = prefix[-1]
        if i == target:
            yield prefix
            return
        for j in vertices:
            if j in prefix:
                continue
            left = budget - b * low[i][j]
            # Triangle inequality for the remaining suffix.
            if left >= b * low[j][target]:
                yield from routes(prefix+[j],left)
    groups = []
    edges = set()
    for source,target in combinations(vertices,2):
        if sq[source][target] > cutoff**2:
            continue
        choices = []
        for path in routes([source],a*(low[source][target]+1)):
            es = [(min(i,j),max(i,j)) for i,j in zip(path,path[1:])]
            edges.update(es)
            choices.append(es)
        groups.append(choices)
    ids = {e:k for k,e in enumerate(sorted(edges),1)}
    clauses = []
    for v in vertices:
        at_v = [z for e,z in ids.items() if v in e]
        for four in combinations(at_v,4):
            clauses.append([-z for z in four])
    count = len(ids)
    for choices in groups:
        alternatives = []
        for es in choices:
            if len(es)==1:
                alternatives.append(ids[es[0]])
            else:
                count += 1
                alternatives.append(count)
                for e in es:
                    clauses.append([-count,ids[e]])
        clauses.append(alternatives)
    print(f"{n} points, {len(groups)} demands, {sum(map(len,groups))} paths, "
          f"{len(ids)} edges, {count} variables, {len(clauses)} clauses")
    return [None]+clauses, count

def verify(clauses,variables,lines):
    # A line consists of the proposed clause, 0, and prior clause numbers.
    # Negate the proposed clause and follow the numbered unit implications.
    for step,line in enumerate(lines,1):
        row = list(map(int,line.split()))
        k = row.index(0)
        clause, reasons = row[:k],row[k+1:]
        require(all(1<=abs(x)<=variables for x in clause))
        true = {-x for x in clause}
        require(all(-x not in true for x in true))
        for index in reasons:
            require(1<=index<len(clauses))
            possible = [x for x in clauses[index] if -x not in true]
            if not possible:
                break
            require(len(possible)==1)
            true.add(possible[0])
        else:
            raise ValueError(f"no contradiction at step {step}")
        clauses.append(clause)
        if not clause:
            print(f"Verified empty clause after {step} reverse unit propagation steps.")
            return
    raise ValueError("missing empty clause")

if __name__ == "__main__":
    name = sys.argv[1] if len(sys.argv)>1 else "main"
    data = json.loads((ROOT/(name+".json")).read_text(encoding="utf8"))
    cnf, nvars = formula(data)
    with gzip.open(ROOT/(name+".rup.gz"), "rt", encoding="ascii") as lines:
        verify(cnf,nvars,lines)
    a,b = data["threshold"]
    print(f"PASS. Every graph of maximum degree 3 on these points has dilation > {a}/{b}.")
