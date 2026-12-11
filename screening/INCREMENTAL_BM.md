# Incremental BCH decoding: research gate

Minisketch lists incremental decoding as an outstanding engineering improvement (https://github.com/bitcoin-core/minisketch). It is not sufficient evidence of a new algorithm: rate-adaptive BCH work already continues Berlekamp-Massey on additional syndromes (https://doi.org/10.1186/1687-6180-2013-166). Rateless IBLTs (SIGCOMM 2024, https://doi.org/10.1145/3651890.3672219) are also a necessary protocol-level competitor.

For deterministic Berlekamp-Massey, a prefix state (locator polynomial, previous polynomial, degree, last discrepancy, shift) suffices to continue the recurrence when extending the same syndrome sequence. If W(c) is work to process 2c syndromes, restart work for a schedule c_i is sum_i W(c_i); resume work is W(c_last). For a quadratic-cost model W(c)=a c^2, doubling gives sum_i W(c_i)/W(c_last)<4/3. Fixed increments of s up to c_last=ms give ratio (m+1)(2m+1)/(6m), asymptotic to m/3. Neither is a universal runtime bound for real BM: early rejection, degree-dependent work, allocation, factorization, and round-trip cost change results.

This screen uses actual public Git tree differences, but retry schedules are constructed and final capacity is chosen from the known difference size for evaluation only. The operation-count proxy excludes all sketch building, root finding, transport, and false-acceptance protection. A failed capacity can be indistinguishable from a different smaller set without additional information. This is an arithmetic screen, not a complete decoder, secure protocol, or state-of-the-art comparison. Do not turn it into a new research direction solely because a deliberately fine retry schedule repeats work.

See incremental_bm_results.json for exact pinned data and measurements. The screening implementation is incremental_bm.py, which requires authenticated gh for public tree reads. No data or third-party source copied to the repository.

## Result and decision

Eight nonempty cases from Minisketch, CRoaring and Vega datasets were evaluated, with one zero-difference case explicitly excluded. The doubling schedule produced 1.375–1.524x arithmetic-work ratios; the unit-increment schedule reached 61.263x only with 182 constructed rounds. This is insufficient to establish a tenfold practical improvement or original algorithm. The pinned read-only reproduction succeeded on all cases. Run `python3 screening/incremental_bm.py screening/incremental_bm_results.json` with authenticated `gh`, or append `gh.exe` on WSL. No changes are made to repositories by this script.
