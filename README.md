# Algorithm Research

Falsification-first research on exact algorithms. Research records through 2026-12-12. This is an exploratory archive, not a claim of state-of-the-art performance.

| Candidate | Status | Evidence |
|---|---|---|
| ANCHOR-Δ | Frozen | Synthetic/proxy exact vector-search experiments; original V6 C++ source recovered |
| QUOTIENT-BFC | Not selected | Exact weighted quotient identity; 512/512 exhaustive checks; negligible reduction on MovieLens prefix |
| DELTA-GRAM | Provisional | Exact all-pairs version distances; 3,234/3,234 real-history pair checks; up to 6.59x native kernel speedup over scalar bitset baseline |
| PARITY-RANGE | Frozen / not selected | Corrected native experiments on three public traces; local-query hybrid reached 15x over a version-checkpoint baseline, but not over direct local scanning; no general advantage or novelty established |
| Incremental BCH decoding | Not selected | 8 nonempty public Git-tree differences; doubling schedule reduced BM field-operation proxy by only 1.38–1.52x; prior work already covers incremental decoding |
| Reference-row triangle aggregation | Not selected | Stanford graph: 11,329,473 triangles exactly; sorted delta halves neighbor visits but is 2.20x slower than forward marking |

| PACK-PULL / PACK-PREFIX | Hold | 6,401 exact per-blob checks including 24 pinned public file versions; bounded endpoint closure; up to 11.82x fewer scanned bytes but only 2.11x Python kernel speedup |

## Reproduce

- ANCHOR-Δ: `g++ -O3 -std=c++20 -mavx2 -ffp-contract=off anchor/anchor_v6.cpp -o anchor-bench` (Boost headers required; no fast-math). Run `./anchor-bench 100000`. The source is archived unchanged, not revalidated in this upload.
- QUOTIENT-BFC: `python3 quotient/check.py` runs all 512 graphs. Optionally pass a local MovieLens u.data file or the historical 128 KiB byte prefix.
- DELTA-GRAM: `g++ -O3 -march=native -std=c++20 delta/bench.cpp -o delta-bench`. Run `python3 delta/extract.py /path/to/repository REV LIMIT | ./delta-bench`. Exact historical revisions are in the results record.
- PARITY-RANGE: see parity/ONLINE.md, parity/PERSISTENT.md and parity/EVENT_BLOCKS.md. The exact event transform and pinned public data are documented in parity/extract_rolling.py and parity/online_results.json. Native code uses GCC 15+, AVX-512 VPOPCNTDQ and prepared query inputs. See [encoding correction](parity/CORRECTION.md) and corrected_results.json before interpreting previous measurements.
- Incremental BCH decoding: `python3 screening/incremental_bm.py screening/incremental_bm_results.json` (authenticated `gh` required); see [screening note](screening/INCREMENTAL_BM.md).

- Reference-row triangle aggregation: compile `screening/reference_join.cpp` or `screening/reference_order.cpp` with `g++ -O3 -march=native -std=c++20`; pipe the output of `python3 screening/reference_join_reproduce.py flights` or `stanford` to the executable (authenticated `gh` required). See [ordering ablation](screening/REFERENCE_ORDER.md).

- PACK-PREFIX: `python3 screening/pack_prefix.py PATH.pack`; public controlled packs: `python3 screening/pack_public_history_reproduce.py --temp-root /path/to/temp` (authenticated `gh` required). See [proof and scope](screening/PACK_PREFIX.md).

See [research notes](RESEARCH.md) and [recorded measurements](results.json). No raw repository contents or rating records are uploaded. Original ANCHOR-Δ V1–V7.2 logs and other versions were not recovered; only the V6 source and historical summary are included. No STAR original-vector experiment or SOTA comparison has been completed.

Research gate: establish mathematical correctness, independently reproducible data and strong baselines, measurable structural benefit, and end-to-end performance before escalating development. Abandon weak candidates regardless of sunk cost.
