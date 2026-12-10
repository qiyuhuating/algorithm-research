# Strong-baseline falsification (2026-12-10)

Packed triangular uint32 distances, row-prefix recurrence, direct Git diff extraction. Modular arithmetic is valid for these nonnegative final distances (bounded by the number of features); negative intermediate corrections are represented modulo 2^32. The AVX-512 VPOPCNTDQ comparator explicitly uses eight 64-bit words per vector operation with scalar tails; the scalar source may also be autovectorized. No claim that this is the fastest possible comparator. In the second pass all five methods use the same input event list, output allocation and alternating test order; build/group cost included. Direct extraction was cross-checked against the archived snapshot extraction by comparing sorted flip-signature multisets. Output correctness verified against the plain bitset on both local histories.

Reproduce with GCC on a CPU supporting AVX-512 VPOPCNTDQ:
    g++ -O3 -march=native -std=c++20 delta/strong_baseline.cpp -o bench
    python3 delta/extract_diff.py REPO REV LIMIT | ./bench

Two attempts at shallow cloning jqlang/jq (depth 1000) timed out; no longer public history was measured. No complete Git-I/O timing or independent machine repetition. Prior kernel numbers are historical observations from a preceding in-memory prototype, not results from this exact archived source. Related work: Graf et al., Hamming Distance Completeness and Sparse Matrix Multiplication, ICALP 2018 (https://doi.org/10.4230/LIPIcs.ICALP.2018.109); Principles of Dataset Versioning (https://pmc.ncbi.nlm.nih.gov/articles/PMC5526644/). Originality unresolved. Do not pursue another micro-optimization cycle without independent long-history evidence or a new mathematical advantage.
