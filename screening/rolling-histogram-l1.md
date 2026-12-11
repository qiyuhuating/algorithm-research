# Rolling-histogram L1 distance screen (2026-12-11)

Exploratory extension of the existing difference-domain method to integer histograms, not a new general L1 algorithm or SOTA claim.

Dataset: https://github.com/vega/vega-datasets/blob/main/data/flights-2k.json, Git blob d9221dc7cd477209bf87e680be3c881d8fee53cd. 2,000 real flight records, sorted by date with stable original-order ties; categories are ordered origin/destination pairs. Construct every length-W rolling histogram for W in {64,256,1024}. These are experimentally defined workloads, not observed production queries.

For nonnegative integer counts h_i(k), define unary threshold bits u_i(k,t)=1[h_i(k)>=t]. Then |h_i(k)-h_j(k)|=sum_t |u_i(k,t)-u_j(k,t)|. Thus L1 distance is exactly Hamming distance on unary threshold bits. On shifting a fixed-length window by one event, if the entering and leaving categories differ, exactly two threshold bits flip; otherwise none flip. Materializing unary snapshots is unnecessary. The existing signed flip-event mixed difference recurrence computes all distances in O(E+sum_k f_k^2+n^2) given the flip lists, where E<=2(n-1), f_k is the number of flips of each threshold bit, and n is the number of windows. Threshold identifiers can be assigned with a hash map using exact equality. Worst-case high-frequency flips still make the pair-update term quadratic; no distribution assumption in correctness. Output alone is quadratic.

Baseline: compact unary bitset after removing invariant thresholds, tested on every pair; additionally 4,096 deterministic pair selections checked by direct histogram L1 per window size. The 64-bit proxy counts pairwise word XOR/popcount plus output as one operation each, vs delta proxy E+sum choose(f,2)+n(n-1)/2; not equal-cost machine operations, no timing and no preprocessing cost comparison. Real flight records are obtained through GitHub; no source data copied to this repository. JavaScript in-memory verification, not LEADER.

```json
[
  {
    "window": 64,
    "versions": 1937,
    "route_categories": 1242,
    "variable_threshold_features": 1304,
    "flip_events": 3868,
    "pair_updates": 5816,
    "output_pairs": 1875016,
    "baseline_64bit_proxy": 41250352,
    "delta_proxy": 1884700,
    "proxy_ratio": 21.887,
    "full_unary_bitset_checks": 1875016,
    "direct_histogram_checks": 4096,
    "correct": true
  },
  {
    "window": 256,
    "versions": 1745,
    "route_categories": 1242,
    "variable_threshold_features": 1464,
    "flip_events": 3486,
    "pair_updates": 3489,
    "output_pairs": 1521640,
    "baseline_64bit_proxy": 36519360,
    "delta_proxy": 1528615,
    "proxy_ratio": 23.8905,
    "full_unary_bitset_checks": 1521640,
    "direct_histogram_checks": 4096,
    "correct": true
  },
  {
    "window": 1024,
    "versions": 977,
    "route_categories": 1242,
    "variable_threshold_features": 1557,
    "flip_events": 1950,
    "pair_updates": 508,
    "output_pairs": 476776,
    "baseline_64bit_proxy": 12396176,
    "delta_proxy": 479234,
    "proxy_ratio": 25.8666,
    "full_unary_bitset_checks": 476776,
    "direct_histogram_checks": 4096,
    "correct": true
  }
]
```

Decision: this is an additional workload screen, not a reason to resume micro-optimizing DELTA-GRAM. A single trace and abstract operation proxy cannot establish a 10x runtime win; native SIMD baselines and a second independent trace remain necessary. Related work: Hamming Distance Completeness and Sparse Matrix Multiplication (https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2018.109). Unary threshold expansion and mixed differences are established mathematical techniques; originality unresolved. LEADER remote calls timed out during this session; no remote native performance experiment completed.
