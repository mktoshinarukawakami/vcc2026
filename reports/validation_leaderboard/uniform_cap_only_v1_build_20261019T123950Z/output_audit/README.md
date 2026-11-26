# Independent output audit — prepared, not run on the real candidate

Status: **PROVISIONAL_IMPLEMENTATION / SYNTHETIC_TESTS_PASS / REAL_OUTPUT_NOT_EVALUATED**.

This helper is confined to the new report directory. It does not render, prep,
authenticate, submit, upload, modify production code/configuration, or write into
Safe. No real prediction or parent dataset has been scanned while preparing it.

`audit_prediction.py` verifies the immutable preregistration SHA
`68a2aa03fdda876785e36e3e66ce6c9093ed232c795279f00284e272cfa0f162`, its
metadata, the SHA-pinned fresh 31-object input audit and coordinate audit, and
SHA-pinned historical Item1 compatibility report and block table. The parent
binding uses the root's fresh full-file parent SHA plus the historical semantic
and block evidence. This helper does not claim to perform a fresh semantic scan
of the parent.

The production entry point requires the exact A/B/C, 300-target, 400-cell,
18,533-gene, 900-block contract. It checks exact target/gene/cell order and obs
names; CSR integer counts, nonnegativity, NaN/Inf absence, and at most 1,000,000
counts per cell; fixed legacy m and seeds; frozen PB and CPM input hashes;
unchanged production source/configuration; render keys; single-pass fixed-m
metrics; actual seed TSV equality and independent legacy-seed reconstruction.
The current render completion receipt must contain integer `rc: 0`.

The one-variable gate requires every A block unchanged, every B/C block outside
the coordinate audit's changed-target set unchanged, and the changed block target
set exactly equal to **B=91 / C=94**. It does not relax the last condition if a D
change disappears after integer rounding. Parent rows are taken from the
SHA-pinned Item1 block table, whose own comparison fields must all show equality.

PB proof concerns identical downstream PB inputs, amplitude, seeds, code, and
render keys. It does not assert identical realised bulk counts under the changed
CPM constraints.

The scanner reads H5AD CSR arrays with h5py in at most 400-row segments. To preserve
the historical semantic definition, it feeds lengths for each 6000-row chunk,
then every segment's canonical indices, then rereads each segment for canonical
int64 values. The byte stream equals the historical scanner's 6000-row CSR byte
stream. No 6000-row CSR matrix is loaded. Duplicate coordinates are rejected;
unsorted unique coordinates are canonicalised within each row. Scalar buffers
and HDF5 caches add overhead; actual full-file RSS remains **UNMEASURED**. Tiny
synthetic tests used 58,376 KiB RSS with no swaps reported by `/usr/bin/time`.

After an authorised fresh render and separate resource review, an operator can
run the checker using a **new** output subdirectory:

```bash
PYTHONDONTWRITEBYTECODE=1 /home/user/vcc/.venv/bin/python \
  /home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/output_audit/audit_prediction.py \
  --render-receipt /ABSOLUTE/PATH/TO/CANDIDATE_RENDER_COMPLETION.json \
  --output-dir /home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/output_audit/real_attempt_01
```

That command has **not** been executed. Only the coordinator may start it after
the real render is authorised and complete. It records `eligible_for_prep=true`
only on PASS, otherwise false. It does not call the completed candidate
`SUBMISSION_READY` or bypass any auth/quota gate.

The reusable `scan_prediction()` also supports the installed prep's decompressed
payload with `allow_exact_float=True, obs_index_mode="numeric"`. This requires
finite, exactly integer-valued floating counts and exact string obs indices
`0..n-1`; genes, contexts, target order, blocks, count limits and semantic byte
order remain enforced. The raw production entry point never sets these options.
The coordinator must independently validate the `.vcc` tar metadata, shape/nnz,
decompression, and exact semantic/block equivalence before admitting that artifact.

Synthetic verification: 32 tests pass, covering independent semantic parity,
sort canonicalisation, chunk grouping, wrong axes/order, CSR corruption,
negative/over-limit/nonfinite/fractional counts, exact change scope, A equality,
seed reconstruction, m/PB/amplitude/code-key drift, calibration, and render gates.
The tiny fixtures are created and removed within this new report directory.

Synthetic logs and source hashes are preserved separately. The full integration
path remains untested on real render outputs; no render/prep success is claimed.
