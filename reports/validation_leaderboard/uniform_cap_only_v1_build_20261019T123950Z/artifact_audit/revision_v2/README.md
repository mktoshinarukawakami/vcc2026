# Artifact audit V2

VERIFIED, 2026-10-20 JST: **61/61 tiny synthetic tests PASS**, GNU time wall 1.66 seconds, maximum RSS 64,620 KiB. This includes the original 28 cases, regressions for both review findings, and actual controller/lifecycle/root-driver provenance gates. Earlier 45-test and 54-test logs are retained. No real prediction or `.vcc` has been opened, decompressed, scanned or frozen. Actual artifact status is **NOT_EVALUATED**.

V2 is a new auditor and test source in this directory. The original sources, tests and logs remain unchanged. `BASE` explicitly points to the original candidate build report root; V2's runtime source manifest and new audit receipt directories belong under `revision_v2`.

## Physical archive policy

Only the installed prep's two direct, regular, nonsparse tar entries are accepted: `meta.json` and `pred.h5ad.zst`, in either order. Every visible member must have the expected contiguous physical offset, with `offset_data == offset + 512`. This rejects GNU LongLink and hidden empty PAX headers that Python's tar iterator otherwise consumes transparently. Extended headers, links, other entries, reserved member types, nonzero trailing bytes and missing tar end markers STOP. This retains the original auditor's rejection of extended archive metadata; this is not a general-purpose importer for every legal tar variant. If a future installed prep output requires size-extension PAX headers, that format change requires review rather than automatic admission.

The zstd parser and bounded decoder retain the original tested requirements: exactly one ordinary complete frame, no concatenated/trailing frames, at most 64 MiB window, bounded block-header work, bounded streaming buffers and decoded byte ceiling. A truncated final checksum is rejected before decoding. No archive member is extracted by pathname.

## H5AD metadata policy and compatibility evidence

The allowed structure is grounded in the installed `vcc/prep.py` encode/slim and packaging implementation. A new **29,320-byte synthetic file** was written using the installed CLI environment's public AnnData writer, without importing `vcc` or running prep. `INSTALLED_WRITER_FIXTURE_SCHEMA.json` records every node and attribute. That legitimate writer fixture, including categorical target/context columns, passes V2 metadata validation and the bounded scanner. Existing hand-built tiny fixtures also pass.

- Root children: mandatory `X`, `obs`, `var`; optional empty `uns`, `obsm`, `obsp`, `varm`, `varp`, `layers`. Root attributes may contain only the standard AnnData encoding pair.
- `X`: exactly CSR `data`, `indices`, `indptr`. Only the standard CSR encoding pair and shape attribute are allowed. Components allow only standard array encoding annotations.
- `obs`: exactly `_index`, `target_gene`, `context`, in that column order. `var`: exactly `_index`, no data columns. Dataframe attributes may contain only `_index`, `column-order` and the standard encoding pair. `_index` must designate `_index`.
- String vectors permit only standard string-array encoding annotations. Target/context categorical groups contain only integer `codes` and string `categories`, standard categorical encoding annotations and an optional boolean `ordered`. Codes and categories permit only their standard encoding annotations. Context categories may contain only A/B/C, including unused categories.
- Empty auxiliary groups permit only standard dict encoding annotations. No unknown attributes or datasets are ignored at any inspected node. Soft/external links, aliased objects, virtual datasets and external dataset storage STOP.

The encoding type/version values match the installed writer: AnnData/CSR/dict version 0.1.0 and dataframe/string-array/categorical/array version 0.2.0. Encoding annotations may be absent, preserving the original tiny fixture contract; any present annotation must match. This option does not allow arbitrary metadata. The bounded scanner continues to independently prove shape, ordered gene axis, ordered context/target blocks, numeric observation index, exact integer-valued float32 counts, nonnegativity, NaN/Inf=0, per-cell cap, block hashes and the complete semantic hash. Raw prediction scanning defaults are unchanged.

## Source and controller bindings

The V2 runtime manifest is the new immutable `revision_v2/SOURCE_MANIFEST.json`, with `status=FROZEN_SOURCE_SNAPSHOT`, all relevant source SHA values and seven resolved `runtime_bindings`: original `prep_controller`, `prep_helper`, `power_helper`, plus `lifecycle_wrapper`, `lifecycle_safety`, `process_classifier`, `root_driver`. Binding paths must be distinct local paths inside this build report tree and present in the manifest's source map. Source hashes are checked at start and before freeze. Original controller receipt source identities deliberately retain the original module paths, and its internal `prep_result_sha256` must equal the independently supplied full-prep-result SHA.

Root supplied the final frozen operational source paths and hashes after its independent safety tests. Those exact pins resolve the initially pending runtime bindings. `SOURCE_MANIFEST_PROPOSAL.json` retains a non-runnable resolved proposal; only the separately frozen runtime manifest may unlock real execution. `SOURCE_BINDING_CHECK.json` records the small source-only manifest check; it is not an artifact audit.

Real auditing also requires hash-pinned `SAFETY_V2_RESULT.json` and `EXECUTION_BINDING.json` next to the actual `CONTROLLER_RESULT.json`. Safety evidence must prove the same full-prep scope was inactive and empty, `safe_to_restore=true`, restoration not deferred, wrapper/lifecycle/original source hashes unchanged, and all change/auth/submit counters exactly zero. Full-prep threshold values must match the original accepted helper. Root-driver binding must prove its own source and operational source pins, accepted unknown-quota build risk, and zero scientific/watchdog/resource changes. Any IDE classification event must match the separately pinned observation's exact process identity and activity limits. An empty event list is allowed when no IDE classification was needed. None of these checks queries or modifies live scopes.

## Commands

Synthetic tests and default check-only invocation require no authentication and read no real artifact:

```bash
cd /home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/artifact_audit/revision_v2
PYTHONDONTWRITEBYTECODE=1 /home/user/vcc/.venv-ce/bin/python test_audit_vcc_v2.py
PYTHONDONTWRITEBYTECODE=1 /home/user/vcc/.venv-ce/bin/python audit_vcc_v2.py
```

Future real command template, **not executed**. Root supplies the exact independently pinned PASS receipts after real render/output audit, prep dry-run and full prep succeed. Only one heavy operation may run at a time. The output directory must be a new direct child of `revision_v2`.

```bash
PYTHONDONTWRITEBYTECODE=1 systemd-run --user --scope --quiet \
  -p MemoryMax=6G -p MemorySwapMax=2G -- \
  /home/user/vcc/.venv-ce/bin/python \
  /home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/artifact_audit/revision_v2/audit_vcc_v2.py \
  --execute-real-audit \
  --vcc /home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1/uniform_cap_only_v1.vcc \
  --output-audit "$PASS_OUTPUT_AUDIT_PATH" \
  --output-audit-sha256 "$PASS_OUTPUT_AUDIT_SHA256" \
  --full-prep-result /home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1/prep_watch/full/RESULT.json \
  --full-prep-result-sha256 "$PASS_FULL_PREP_RESULT_SHA256" \
  --prep-controller-receipt "$PASS_FULL_PREP_CONTROLLER_RESULT_PATH" \
  --prep-controller-receipt-sha256 "$PASS_FULL_PREP_CONTROLLER_RESULT_SHA256" \
  --prep-safety-receipt "$PASS_FULL_PREP_SAFETY_V2_RESULT_PATH" \
  --prep-safety-receipt-sha256 "$PASS_FULL_PREP_SAFETY_V2_RESULT_SHA256" \
  --prep-execution-binding "$PASS_FULL_PREP_EXECUTION_BINDING_PATH" \
  --prep-execution-binding-sha256 "$PASS_FULL_PREP_EXECUTION_BINDING_SHA256" \
  --source-manifest-sha256 "$FROZEN_V2_SOURCE_MANIFEST_SHA256" \
  --output-dir /home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/artifact_audit/revision_v2/NEW_REAL_AUDIT_ATTEMPT
```

Only a complete real independent PASS permits new artifact metadata and `COMPLETE` evidence. The successful artifact status is `READY_FOR_HUMAN_AUTH_AND_SUBMIT`; operator status is `STOP_PENDING_HUMAN_EPHEMERAL_AUTH`. Account/quota stay UNKNOWN. No code here reads credentials, authenticates, creates an entry, uploads or submits. Resource authorization for render/prep does not provide an authentication bypass.
