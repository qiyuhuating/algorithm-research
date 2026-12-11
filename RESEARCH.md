# Research record

## ANCHOR-Δ (frozen)

Historical reported V2–V5 synthetic/proxy experiments include 945/945 correct V4 queries (up to 83.51x versus its baseline), V5 adversarial checks reported as 100%, and correction of an earlier upper-bound violation. V6 reported 1,500/1,500 arithmetic-oracle checks and a maximum 208.02x on synthetic million-vector data. These are historical reports, not independent reruns; baseline quality, full raw logs and V7.2 source were not recovered. No real STAR original-vector validation or state-of-the-art claim. The recovered V6 source is preserved without modification.

## QUOTIENT-BFC (not selected)

Partition each side of a simple bipartite graph by identical neighbor sets. Let a_i and b_k be class sizes, and c_ij=sum(b_k for k in N(i) intersection N(j)). The exact butterfly count is sum over i<j of a_i*a_j*choose(c_ij,2), plus sum over i of choose(a_i,2)*choose(c_ii,2). This follows by partitioning all pairs of left vertices by their equivalence classes. Weighted wedge enumeration on either side gives expected O(m+m'+min_S sum_{v in S} choose(d'(v),2)) with sorted input adjacency and exact hash grouping; hash-table costs are expected, and preprocessing unsorted lists may cost more. For K_n,n this removes cubic wedge enumeration but explicit input still takes quadratic time. The real MovieLens prefix showed only 6 fewer wedges (0.0161%); no wall-clock advantage established. Full official download failed TLS verification; a complete public-mirror transfer timed out. Prefix hash and provenance are recorded. BFC-VP, BFC-VP++, WB-index and ParButterfly are relevant baselines, none executed here.

## DELTA-GRAM (provisional)

For binary vectors x_i, define d_i=x_i-x_(i-1), C_ij=<d_i,d_j>, and P_ij=sum_{a<=i,b<=j} C_ab. Then P_ij=<x_i-x_0,x_j-x_0>; H_ij=P_ii+P_jj-2P_ij equals Hamming/symmetric-difference distance. Jaccard follows from set cardinalities and H. Given E changes and f_k changes per feature, expected work is O(E+sum f_k^2+n^2) (grouping and log parsing costs depend on representation). Explicit all-pairs output has Omega(n^2) size. For the mixed difference recurrence, H_ij=H_(i-1,j)+H_(i,j-1)-H_(i-1,j-1)-2<d_i,d_j> for i>j>0, with H_ii=0 and first column derived from changes relative to x_0. Identical flip-time signatures (including complementary initial states) have identical pairwise disagreement indicators and can be replaced by multiplicities. Signs alternate; the sign of the initial flip cancels in each product.

Real datasets use first-parent Git snapshots and features (path, blob ID). All invariant features removed from the bitset comparator. Kernel-only native timings use GCC 15.2.0, -O3 -march=native, median of 15 batches of 1000 calls, no explicit SIMD-specific tuning. No preprocessing time, full baseline literature validation, AVX-512 comparison, or independent repetitions across machines. The operation-count proxy is not a CPU instruction count. A 10x end-to-end result remains unverified. The exact feature definition means changes of a file's content count as removal plus insertion; this is not a semantic source-code distance. The two history samples are small and locally available, not independently verified public data. Candidate retained for further falsification, not declared novel.

## PARITY-RANGE (frozen / not selected)

The task is exact range parity cardinality: given a sequence of coordinate flips, count the coordinates with odd multiplicity in an interval. It is equivalent to the Hamming distance between two prefix parity vectors. This is a known problem; for small alphabets, prefix XOR and popcount are a direct solution. See https://www.geeksforgeeks.org/dsa/queries-to-count-characters-having-odd-frequency-in-a-range-l-r/ and the dynamic odd-frequency query discussion at https://codeforces.com/blog/entry/121342.

Three exact strategies were tested on public Vega datasets:
- Wavelet signed-pair range counting removes the need to know queries in advance, but was slower than sampled checkpoint bitmaps.
- Persistent path-copying trees had O(E log D) node storage and expensive root-difference traversal. On the 200k trace they used 55.1 MB versus 8.38 MB for version checkpoints and were much slower.
- Event-aligned checkpoints store parity bitmaps every B events and scan short intervals directly. With W=ceil(D/64) words and B=Theta(W), query time is O(min(k,W)) word operations, storage O(E+D) words, and preprocessing O(E) word operations. This is deterministic and distribution-free, but is a direct checkpointing trade-off rather than an established novel contribution.

On the 200k flight trace, factor-2 event blocks used 7.06 MB and answered 100,000 constructed local queries in 4.11 ms versus 107.07 ms for version-sampled checkpoints, while 2,000 random long queries took 2.72 ms versus 2.29 ms. The local speedup is workload-specific; the query distribution was generated, not collected from a production system. On the smaller traces, the hybrid did not beat the strongest long-query baseline. All results and exact source are in parity/online_results.json, parity/persistent_results.json and parity/event_blocks_results.json.

Conclusion: preserve the implementations as negative controls and an engineering baseline, but do not continue tuning this as a novel research direction. The next candidate must solve a less-trivial problem with a pre-development proof of advantage and public real workloads.

## Next screening queue (not yet selected)

Cyclic multiway joins under skew and strict memory budgets are a candidate, not a commitment. The AGM bound gives a distribution-independent output-size ceiling, while binary plans can materialize much larger intermediate relations. Existing WCOJ algorithms (NPRR and Leapfrog Triejoin), modern systems and recent work must be treated as strong baselines. First determine whether there is a specific unresolved bottleneck in CPU cache behavior, memory footprint or adaptive partitioning; otherwise reject the candidate before implementation. Potential public data includes the current Join Order Benchmark / IMDb-derived dataset, but full-scale download and query selection must be justified before use.
