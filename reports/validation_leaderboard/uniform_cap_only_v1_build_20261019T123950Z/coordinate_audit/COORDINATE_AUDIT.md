# uniform-cap-only-v1 input coordinate audit

**VERIFIED / PASS.** This is an input audit, not authorization or evidence that render/prep/submit has run. Account and quota remain outside this audit.

| context | changed coordinates vs toki315 | changed targets | outside frozen gated coordinates | promoter changes | non-neighbor changes |
|---|---:|---:|---:|---:|---:|
| A | 0 | 0 | 0 | 0 | 0 |
| B | 135 | 91 | 0 | 0 | 0 |
| C | 135 | 94 | 0 | 0 | 0 |

All unchanged float64 coordinates are bit-identical, including a check for hidden signed-zero differences. Every output row exactly matches both an independently constructed `min(D, cap)` expectation and the existing audited `apply_cap` function. NaN/Inf counts are zero. All stored Item2 coordinate values, change flags and exact changed-coordinate sets agree with the fresh mmap audit.

The 489 on-axis pair coordinates include 227 frozen gated coordinates. The 66 promoter coordinates have zero overlap with gated 2–50 kb coordinates. Saved Orion raw values reproduce every saved sign-gate boolean. No Orion arrays were loaded or rebuilt. Distance bands remain `2000 < dist <= 50000`, with `dist <= 10000` assigned to the 2–10 kb band. Caps remain −0.22 and −0.12, with replacement only when the old value is greater than the cap. Pair selection, cap values and the production function were not changed.

A's 134 changes recorded by Item2 are relative to its **uncapped promoter D**. They are not new candidate changes: candidate A equals the parent's already capped A, with zero changed coordinates. B/C candidates use the existing audited capped files; no D file was rebuilt or written.

The fixed target axis (300 per context), gene axis (18,533), legacy explicit m (`A=1.54, B=1.595, C=1.6607`), source coverage, context-target table and seed-map semantics were verified. The legacy seed TSV and canonical JSON encodings have different file hashes but the same 2,700 records; both hashes match their frozen reference. Full changed-target lists and sorted-newline hashes are in the JSON receipt.

PB A/B/C are the locked downstream `v11_D_pb_{A,B,C}_nb50.npy` files. Their checksums are bound to the root's fresh 31/31 streaming checksum audit. PB arrays were not loaded or reconstructed; no raw PB D was used as a parity or render input.

Evidence:

- [Machine-readable receipt](attempt_01/COORDINATE_AUDIT.json)
- [Changed A coordinates](attempt_01/CHANGED_COORDINATES_A.json)
- [Changed B coordinates](attempt_01/CHANGED_COORDINATES_B.json)
- [Changed C coordinates](attempt_01/CHANGED_COORDINATES_C.json)
- [Audit script](audit_coordinates.py)
- [Root streaming checksum evidence](../INPUT_HASH_AUDIT.json)

The script SHA-pins the existing Item2 production source and AST-extracts only its CAP assignment and pure `apply_cap` function. It does not import the project package, execute source-module top-level code, or run the old Item2 harness (which would rebuild Orion inputs). Matrix reads use `mmap_mode='r'`; comparisons are row-bounded. The existing function's copied result occupies approximately 44.5 MB per context and is released before the next context.

Measured audit interval: **0.570939982 seconds**; Python process peak RSS: **293,152 KiB**. The executor observed **1.537059021 seconds** for process invocation including startup. Only one attempt was run, with exit code 0 and empty stderr. Render, prep, submit, upload, credential reads, network requests, production mutations and Safe mutations: **all 0**.

This receipt verifies existing input artifacts only. Prediction-level one-variable checks, render resources and the full prepared artifact are **NOT_EVALUATED** here. Saved sign-gate raw values are verified against their hash-pinned table, not independently re-derived from upstream Orion data.
