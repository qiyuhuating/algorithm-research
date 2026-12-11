# Correction: rolling-histogram threshold encoding

The original persistent and event-block experiments used a temporary encoder that toggled (incoming category, count before increment), rather than (incoming category, count after increment). Those measurements remain internally valid for their encoded binary flip sequences, but do not constitute a correct rolling L1 workload. The committed extractor already uses the correct rule. The online wavelet experiment used that correct extractor and is unaffected.

Recompiled both committed benchmark sources and used the pinned repository extractor, checked 512 independently sampled exact integer histogram distances per dataset against direct odd-frequency scans, and reran the native comparisons. See corrected_results.json, which supersedes the previous persistent and event-block results for rolling L1 claims. Original records are preserved for transparency. No claim of a general speedup or novelty follows from these results.
