# Persistent path-copying comparison

**Historical result:** the original workload used an incorrect entering-category threshold. See [CORRECTION.md](CORRECTION.md) and [corrected_results.json](corrected_results.json) for the authoritative rolling-L1 rerun. The original record below is preserved only as evidence for its binary parity workload.

This is a negative-control experiment for exact historical parity/Hamming queries. Each event flips one coordinate. A path-copying persistent binary segment tree stores each checkpoint root. Two roots are compared recursively: identical node IDs skip unchanged subtrees; otherwise both children are visited. The query is exact and has worst-case O(D) time, while each flip creates O(log D) nodes and uses O(E log D) space. This is standard persistence and structural sharing, not a novel algorithm.

The benchmark compares the persistent tree with an 8 MiB-budget sampled checkpoint bitset and direct event scanning for short intervals. Data are the pinned public sources in online_results.json; transform them with python3 parity/extract_rolling.py flights, birdstrikes, or flights200k and pipe to the executable. Compile persistent.cpp using GCC 15+ with -O3 -march=native -std=c++20 on an AVX-512 VPOPCNTDQ host.

The 200k trace has 399,410 threshold-flip events and 127,966 encoded coordinates. It uses published time-of-day ordering and (distance, delay) categories; it is not a production log. Queries are synthetic: random long intervals and local intervals of at most 32 checkpoints. Build time is reported separately. Memory counts vector capacities for the index and its query scratch, excluding shared inputs, queries, outputs, stack and allocator metadata.

The persistent tree loses badly on both query classes despite lower index storage on the two small traces. On the 200k trace it uses 55.1 MB versus 8.38 MB for the checkpoint index and is much slower. Direct event scanning dominates local queries. This falsifies path-copying as a useful general replacement here. Preserve the result as a negative control; do not iterate on it without a new structural idea.
