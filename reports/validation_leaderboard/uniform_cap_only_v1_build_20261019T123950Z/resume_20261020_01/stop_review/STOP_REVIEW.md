# Uniform-cap-only-v1: output audit STOP

**VERIFIED: render process completed PASS; independent output audit FAIL. Prep is prohibited.** No submission or authentication occurred. The exact persisted failure is `changed block target set differs from preregistered D changed-target set`, raised at `audit_prediction.py:248` from the comparison call at line 423. Source SHA matches the failed receipt: `bf8f9fecf24e39287cf831e75aa618f0ef32d8f9859516c9c5daf407ec7c2008`.

Render took 2,086.218365412 seconds (34 minutes 46 seconds). Its persisted completion receipt records prediction SHA `bfa81530c616ed3b1f33d9d07ffc3d1c4c8c8c3d0687e13942b9558d854522a8` and 19,202,912,128 bytes. This review did not read or hash the raw prediction. The render scope was verified inactive/empty and AC sleep restored to 180 seconds. Output audit took 177.05914396000026 seconds, maximum RSS 246,132 KiB.

The pinned code path reached this failure after the full scanner returned, dimensions/900 blocks and metadata layouts passed, and all candidate/parent block identity keys matched. These are **control-flow inferences**, not a retained independent scan PASS receipt. The complete audit verdict remains FAIL.

**A's 300-block equality, actual B/C changed target sets, missing/extra targets, presence of any out-of-scope difference, and full semantic SHA are UNKNOWN.** The exception discarded local scan/comparison values. `BLOCK_AUDIT.tsv` is absent because the script writes it only after a complete PASS. Set mismatch alone does not prove extra changes: it can also mean an expected D change produced no final count difference. No cause has been verified and this is not grounds to weaken the frozen gate.

Static legacy collapse review found one RNG stream per context, with draws shaped by the fixed 400 cells and control-derived untested-gene mask/target exclusion. Count values do not determine those draw shapes. That source alone provides no evidence that a cap-induced count change shifts later targets' collapse RNG stream. Quantization or other suppression of a changed D row is only an **UNVERIFIED hypothesis**; no raw rescan or experiment was run.

Persisted B/claim values are A `0.9523875282326448`, B `0.9505510304335627`, C `0.9500717167885231`; frozen m values remain `1.54 / 1.595 / 1.6607`. Small metric receipts, exact resource labels and the requested 21-item status record are preserved in [STOP_REVIEW.json](STOP_REVIEW.json).

**STOP_OUTPUT_SCOPE_AUDIT_FAIL_PREP_PROHIBITED.** Preserve the partial artifacts. No automatic retry, rescan, rerender, prep, gate/plan change or submit. Await human judgment.
