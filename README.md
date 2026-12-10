# Algorithm Research

Falsification-first research on exact algorithms. Research records as of 2026-12-10. This is an exploratory archive, not a claim of state-of-the-art performance.

| Candidate | Status | Evidence |
|---|---|---|
| ANCHOR-Δ | Frozen | Synthetic/proxy exact vector-search experiments; original V6 C++ source recovered |
| QUOTIENT-BFC | Not selected | Exact weighted quotient identity; 512/512 exhaustive checks; negligible reduction on MovieLens prefix |
| DELTA-GRAM | Provisional | Exact all-pairs version distances; 3,234/3,234 real-history pair checks; up to 6.59x native kernel speedup over scalar bitset baseline |

## Reproduce

- ANCHOR-Δ: `g++ -O3 -std=c++20 -mavx2 -ffp-contract=off anchor/anchor_v6.cpp -o anchor-bench` (Boost headers required; no fast-math). Run `./anchor-bench 100000`. The source is archived unchanged, not revalidated in this upload.
- QUOTIENT-BFC: `python3 quotient/check.py` runs all 512 graphs. Optionally pass a local MovieLens u.data file or the historical 128 KiB byte prefix.
- DELTA-GRAM: `g++ -O3 -march=native -std=c++20 delta/bench.cpp -o delta-bench`. Run `python3 delta/extract.py /path/to/repository REV LIMIT | ./delta-bench`. Exact historical revisions are in the results record. Compilation and output binaries are not tracked.

See [research notes](RESEARCH.md) and [recorded measurements](results.json). Native DELTA-GRAM measurements exclude preprocessing and use small local histories. Public availability of exact commits was not independently established. The MovieLens prefix is not a random sample. No raw repository contents or rating records are uploaded. Original ANCHOR-Δ V1–V7.2 logs and other versions were not recovered; only the V6 source and historical summary are included. No STAR original-vector experiment or SOTA comparison has been completed.

Research gate: establish mathematical correctness, independently reproducible data and strong baselines, measurable structural benefit, and end-to-end performance before escalating development. Abandon weak candidates regardless of sunk cost.
