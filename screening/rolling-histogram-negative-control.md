# Independent low-cardinality trace: negative control

Public data: https://github.com/vega/vega-datasets/blob/main/data/seattle-weather.csv, Git blob 0f38b53bdc1c42c5e5d484f33b9d4d7b229e0e59, 1461 daily observations sorted by date. The recorded weather category is the event identifier. The same synthetic window workload is applied to this real sequence, not an observed query log. Exact full unary-bitset comparisons and 4,096 deterministic direct histogram selections per window were executed in the JavaScript tool runtime, not LEADER.

```json
[
  {
    "window": 64,
    "versions": 1398,
    "categories": 5,
    "variable_threshold_features": 154,
    "flip_events": 1616,
    "pair_updates": 11629,
    "output_pairs": 976503,
    "baseline_64bit_proxy": 3906012,
    "delta_proxy": 989748,
    "proxy_ratio": 3.9465,
    "full_unary_bitset_checks": 976503,
    "direct_histogram_checks": 4096,
    "correct": true
  },
  {
    "window": 256,
    "versions": 1206,
    "categories": 5,
    "variable_threshold_features": 275,
    "flip_events": 1444,
    "pair_updates": 5316,
    "output_pairs": 726615,
    "baseline_64bit_proxy": 4359690,
    "delta_proxy": 733375,
    "proxy_ratio": 5.9447,
    "full_unary_bitset_checks": 726615,
    "direct_histogram_checks": 4096,
    "correct": true
  },
  {
    "window": 1024,
    "versions": 438,
    "categories": 5,
    "variable_threshold_features": 239,
    "flip_events": 520,
    "pair_updates": 986,
    "output_pairs": 95703,
    "baseline_64bit_proxy": 478515,
    "delta_proxy": 97209,
    "proxy_ratio": 4.9225,
    "full_unary_bitset_checks": 95703,
    "direct_histogram_checks": 4096,
    "correct": true
  }
]
```

The data show that sparse *changes per step* alone do not guarantee a large advantage: the same threshold bits may flip repeatedly, and a small category alphabet permits a direct integer-histogram baseline. The proxy is not a hardware timing or the strongest L1 baseline. The flight results justify testing the workload on native hardware only when it is reachable; they do not establish SOTA or tenfold runtime improvement. Reproduction source: rolling_histogram_l1.mjs; download both named dataset blobs (script checks SHA-1 Git blob identities). The core screen function was executed in memory, Node CLI wrapper not executed. No process files created.
