# Event-aligned checkpoint hybrid

**Historical result:** the original workload used an incorrect entering-category threshold. See [CORRECTION.md](CORRECTION.md) and [corrected_results.json](corrected_results.json) for the authoritative rolling-L1 rerun. The original measurements below are preserved only as evidence for their binary parity workload.

For a sequence of E coordinate-flip events over D coordinates, a query asks for the number of coordinates whose event count in [l,r) is odd. Let W=ceil(D/64). Store the complete parity bitmap only at every B events. For a query with k events, either scan the k events directly or XOR the two surrounding checkpoint bitmaps and correct at most 2B boundary events.

Choose B=Theta(W). The exact query cost is O(min(k, W+B)) = O(min(k,D/64)) word operations, with a constant-factor threshold. The index stores O((E/B)W + D) = O(E+D) words for constant B/W. Construction takes O(E + (E/B)W) = O(E) word operations. This is deterministic and does not assume a frequency distribution. The formula is a direct checkpointing trade-off, not a novelty claim; related odd-frequency range queries already use prefix XOR when the universe is small.

The benchmark uses the pinned datasets in online_results.json and the existing parity/extract_rolling.py loader. Build with GCC 15+ and -O3 -march=native -std=c++20 on an AVX-512 VPOPCNTDQ host. Input format is n D E, n prefix event offsets, then E coordinate IDs.

For the 200k flight trace, B=1000 (factor 2) uses 7.06 MB of index and query scratch, answers 100,000 local queries in 4.11 ms versus 107.07 ms for version-sampled checkpoints, and answers 2,000 random long queries in 2.72 ms versus 2.29 ms. This is a useful workload-specific improvement, not a general 10x algorithmic win. The local-query workload is synthetic and bounded to 32 checkpoint steps. On the smaller traces, long-query latency remains slower than version checkpoints, though memory is substantially smaller.

This is a deterministic engineering baseline. Freeze it after recording the result; do not claim novelty or SOTA. Any further work must first establish a real application where short-range queries and constrained memory occur together, and compare against a direct prefix-XOR bitset implementation.
