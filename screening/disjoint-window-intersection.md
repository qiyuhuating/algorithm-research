# Candidate screen: exact disjoint-window intersection (2026-12-11)

Status: HOLD, not a research breakthrough. The mathematical reduction is verified; novelty, real-trace performance and superiority to established data structures remain unverified.

## Problem and reduction

For a sequence of N entity identifiers and two disjoint inclusive windows [a,b], [c,d], with b<c, count the number of distinct entities present in both.

For each entity with sorted occurrence positions f[0],...,f[m-1], create a 4D point (f[i], f[i+1], f[j-1], f[j]) for every i<j. The query counts points satisfying:

    a <= p <= b < next_p
    prev_q < c <= q <= d

Proof: an entity present in both windows has exactly one witness pair, its last occurrence at or before b and its first occurrence at or after c. The inequalities force exactly these choices and ensure both occurrences lie in their respective windows. Conversely any counted point witnesses an entity in both windows. There is no distribution assumption.

There are P=sum_x binom(f_x,2) points; 4D orthogonal box counting is sufficient. A straightforward offline multidimensional divide-and-conquer bound is O((P+Q) log^3(P+Q)) for Q queries, using constant-size inclusion-exclusion for each box. This is a theoretical bound, not a benchmark result.

If only entities with f_x<=T are indexed, P_light<=N(T-1)/2. Heavy entities are at most floor(N/(T+1)); two binary-search membership tests per heavy entity per query suffice. The resulting bound is O((NT+Q) log^3(NT+Q) + Q N log(N)/(T+1)), in addition to reading and grouping the input. The point count can be computed before constructing the index.

## Counterevidence and related work

For adjacent windows (c=b+1), simply use distinct([a,b])+distinct([c,d])-distinct([a,d]); three ordinary distinct-range queries suffice. This special case has no new asymptotic advantage.

For general disjoint windows, concatenating each arbitrary set as a separate block embeds ordinary set intersection queries. Thus a broad guarantee should not be asserted without confronting set intersection complexity. Established work: Kopelowitz, Pettie and Porat, Dynamic Set Intersection (https://arxiv.org/abs/1407.6755); Goldstein et al., Towards Optimal Set-Disjointness and Set-Intersection Data Structures (https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2020.74); Chan and Pătraşcu, Counting Inversions, Offline Orthogonal Range Counting, and Related Problems (https://doi.org/10.1137/1.9781611973075.15). The underlying geometric counting and heavy/light split are standard techniques. Novelty of this particular combination is not established.

SNAP email-Eu-core-temporal has N=332334 events, 986 vertices, 24929 static edges (https://snap.stanford.edu/temporal-motifs/data.html). For sender identifiers (at most 986 distinct), convexity forces at least 55,840,900 unfiltered points; for ordered-edge identifiers (24929 distinct), at least 2,051,803 points. These are analytic lower bounds derived from published dataset totals, not actual computed trace statistics. A 16-byte four-coordinate record alone would require at least 893,454,400 bytes or 32,828,848 bytes respectively, before indexing overhead. The heavy/light version could reduce the point count, but its true advantage depends on measured frequencies, query volume and window sizes. No raw trace has been downloaded or timed in this session.

## Exhaustive identity validation

In the ChatGPT Python runtime (not LEADER), both the unfiltered point representation and the T=3 heavy/light variant passed all 336,456 valid disjoint-window queries over all 3,276 ternary sequences of length 2 through 7. This checks correctness only, using point scanning, not a fast geometric data structure. The following reproduces both checks.

```python
from bisect import bisect_left
from collections import defaultdict
from itertools import product, combinations

def hit(f,a,b):
    i=bisect_left(f,a)
    return i<len(f) and f[i]<=b

def points(groups):
    return [(f[i],f[i+1],f[j-1],f[j])
            for f in groups for i,j in combinations(range(len(f)),2)]

def count(pts,a,b,c,d):
    return sum(a<=p<=b<sp and pq<c<=q<=d for p,sp,pq,q in pts)

arrays=checks=0
for n in range(2,8):
    queries=[(a,b,c,d) for a in range(n) for b in range(a,n)
             for c in range(b+1,n) for d in range(c,n)]
    for s in product(range(3),repeat=n):
        occ=defaultdict(list)
        for i,x in enumerate(s):
            occ[x].append(i)
        all_points=points(occ.values())
        light=points(f for f in occ.values() if len(f)<=3)
        heavy=[f for f in occ.values() if len(f)>3]
        for a,b,c,d in queries:
            expected=len(set(s[a:b+1])&set(s[c:d+1]))
            assert count(all_points,a,b,c,d)==expected
            assert count(light,a,b,c,d)+sum(
                hit(f,a,b) and hit(f,c,d) for f in heavy)==expected
            checks+=1
        arrays+=1
assert (arrays,checks)==(3276,336456)
print(arrays,checks)
```

Decision: retain the identity only. Do not build an index until a real workload with explicit query parameters gives a compelling operation and memory budget against window bitsets, scanning the shorter window plus occurrence-list membership, and established offline methods. LEADER and VPS were offline, so no native performance experiment was performed. Other screened directions: ordinary incremental SpMM (https://arxiv.org/abs/2610.19489), ordinary computation-friendly matrix compression (https://arxiv.org/abs/2610.35362), and ordinary temporal motif counting (https://snap.stanford.edu/temporal-motifs/); established techniques preclude claims of novelty based only on those generic ideas. Existing ANCHOR-Delta, QUOTIENT-BFC and DELTA-GRAM results are unchanged.
