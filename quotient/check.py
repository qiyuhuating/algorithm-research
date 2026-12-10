import collections
import hashlib
import itertools
import json
import sys
from pathlib import Path

def choose2(x):
    return x * (x - 1) // 2

def group(graph):
    groups = {}
    ids = {}
    weights = []
    for u, ns in graph.items():
        key = tuple(sorted(ns))
        if key not in groups:
            groups[key] = len(groups)
            weights.append(0)
        i = groups[key]
        ids[u] = i
        weights[i] += 1
    return groups, ids, weights

def analyze(edges, peel=False):
    a, b = collections.defaultdict(set), collections.defaultdict(set)
    for x, y in edges:
        a[x].add(y)
        b[y].add(x)
    original = [len(a), len(b), sum(map(len, a.values()))]
    if peel:
        while True:
            al = [x for x, v in a.items() if len(v) < 2]
            bl = [y for y, v in b.items() if len(v) < 2]
            if not al and not bl:
                break
            for x in al:
                for y in a.pop(x):
                    b[y].remove(x)
            for y in bl:
                for x in b.pop(y):
                    a[x].remove(y)
    ca, ai, aw = group(a)
    cb, bi, bw = group(b)
    qa = [set(bi[y] for y in key) for key in ca]
    qb = [set(ai[x] for x in key) for key in cb]
    wedges = lambda g: sum(choose2(len(v)) for v in g)
    metrics = dict(original=original, core=[len(a), len(b), sum(map(len,a.values()))],
                   classes=[len(ca),len(cb)], quotient_edges=sum(map(len,qa)),
                   baseline_layer_wedges=min(wedges(a.values()),wedges(b.values())),
                   vp_scan_bound=sum(min(len(v),len(b[y])) for v in a.values() for y in v),
                   quotient_layer_wedges=min(wedges(qa),wedges(qb)))
    if wedges(qa) < wedges(qb):
        qa, qb, aw, bw = qb, qa, bw, aw
    total = sum(choose2(aw[i])*choose2(sum(bw[k] for k in v)) for i,v in enumerate(qa))
    seen = {}
    for k,v in enumerate(qb):
        for i,j in itertools.combinations(sorted(v),2):
            old = seen.get((i,j),0)
            w = bw[k]
            total += aw[i]*aw[j]*(old*w+choose2(w))
            seen[i,j] = old+w
    ref = sum(choose2(len(x & y)) for x,y in itertools.combinations(a.values(),2))
    assert total == ref, (total, ref)
    return dict(metrics, butterflies=total)

def main():
    all_edges = list(itertools.product(range(3), repeat=2))
    for mask in range(512):
        analyze([e for i,e in enumerate(all_edges) if mask >> i & 1])
    print("exhaustive_3x3=512/512")
    if len(sys.argv) == 2:
        raw = Path(sys.argv[1]).read_bytes()
        lines = raw.split(b"\n")
        if not raw.endswith(b"\n"):
            lines = lines[:-1]
        edges = [tuple(map(int,line.split()[:2])) for line in lines if line.strip()]
        print(json.dumps(dict(sha256=hashlib.sha256(raw).hexdigest(),**analyze(edges,peel=True))))

if __name__ == "__main__":
    main()
