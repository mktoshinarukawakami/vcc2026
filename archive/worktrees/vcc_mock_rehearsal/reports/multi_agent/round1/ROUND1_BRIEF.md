# VCC2026 Multi-agent Round 1 — shared brief (read this first)

Root/Coordinator: the main session. Six independent, READ-ONLY analysts. Date 2026-10-16 (JST).

## Question
Which next experiment (if any) has positive expected value for the FINAL score (contexts D/E/F, 300 NEW targets,
new cells; data released 2026-10-22; deadline 2026-11-05 23:59 UTC), given a frozen production baseline?

## Frozen baseline (VERIFIED; do not re-litigate)
`evidence_pack/production-valcheck-v1/BASELINE_FACTS.yaml` (+ MANIFEST.json). production-valcheck-v1, entry
hJ6rKdMfhVja1qIBo3zH, Overall 0.149434 (self_best, production_sanity_pass, not strong_pass). Raw: PDS 0.818242,
MSE 0.919140, NMAE 0.953395, FID 0.504858, REACH 0.136674, JAC 0.030873. vs toki315 (0.148632): ~69 % of the
component-score gain is REACH; MSE essentially unchanged. Uniform neighbor cap + calibrated per-context m + stable
seeds changed together -> NO attribution to any single change. The Safe baseline (production profile, git
2745444, resolved spec b99746de…) is not changed. The remaining validation submission of the day is NOT used.
This baseline is NOT a Round 1 candidate result.

## Candidates (names from the user; the details below are the Coordinator's reading — flag disagreements)
| id | candidate | initial verdict (ceiling) | allowed now |
|---|---|---|---|
| A | KOLF2.1J genome-scale CRISPRi hiPSC atlas as an additional perturbation-response source | GO_METADATA_ONLY_PREFLIGHT | metadata only; heavy_download_allowed false; implementation_allowed false |
| B | reliability-weighted integration: replace fixed source vote weights (3:1:1 K562-GWPS/HCT116/HEK293T, sign vote + agreement shrink) with per-source / per-target reliability weights | HOLD_UNTIL_NEW_SOURCE_PASSES_RELIABILITY | nothing |
| C | context-conditioned transfer gain: a per-context (control-derived) gain on the transferred response, as reported in top-team notes | POST_FINAL_OR_LIGHTWEIGHT_RESEARCH_ONLY | nothing |
Your verdict recommendation may be equal to or STRICTER than the ceiling, never looser.

## Not allowed in Round 1 (anyone)
KOLF heavy download (h5ad or viewer chunks), source integration, candidate code, D build, render, prep, any
validation or final submission, git commits, edits to any existing file. You write ONLY your own output file(s).

## Where the evidence is
- `evidence_pack/production-valcheck-v1/` — baseline facts, result + raw status JSON, relabel + block mapping
  audits, prep resource report, spec + resolved spec, calibration artifacts, D/PB hashes, mock render validation.
- `kolf_metadata_audit/KOLF_METADATA_AUDIT.md` (+ `raw_metadata/`, `coverage_validation_panel.json`).
- Project history: `/home/user/vcc/reports/` (e.g. `submissions_since_1005.md`, `self_best_checksums.md`,
  `loco_benchmark.md`, `*_status_raw.json`), `/home/user/vcc/docs/` (`chatgpt_consult_2026-10-13.md`,
  `production_schedule.md`, `current_base_recipe.md`, `dataset_notes/`), project memory notes
  `/home/user/.claude/projects/-home-user-vcc/memory/*.md` (index: MEMORY.md), project rules
  `/home/user/vcc/CLAUDE.md`.
- Production code (read-only): `/home/user/vcc_mock_rehearsal/src/vcc2026/production/`,
  `/home/user/vcc_mock_rehearsal/scripts/production/`, `configs/production.yaml`.

## Standing project rules relevant here
- One variable per real-leaderboard submission; pre-registered prediction + decision rule before submitting.
- Local evaluations (harness, LOCO) have repeatedly disagreed with the leaderboard; "local PDS-only up" is not
  evidence; local PDS down = reject.
- Validation A/B/C does not count for the final; prefer rules derivable from control cells over validation-tuned values.
- Heavy jobs are serial on a 25 GB-RAM machine (D rebuild ~6 h, render ~1 h, prep 15-47 min, upload ~12 min);
  2 submissions/day (UTC reset).
- Schedule (docs/production_schedule.md): 10/22 release -> preflight -> first final-panel submission (safety net);
  10/24-11/1 single-variable experiments; 11/2 freeze; 11/4 final; 11/5 spare. Backup operator unresolved (10/21).

## Output contract (every analyst)
Write `agent_outputs/<your_id>.md` with exactly these sections:
1. Scope and method (what you read; cite paths/lines)
2. VERIFIED facts used (each with its evidence path)
3. UNVERIFIED claims (including KOLF claims) and how each could be verified
4. External data required (size, access, approval needed)
5. Hard vetoes (conditions that must stop a candidate; say which candidate)
6. Estimated transfer value for D/E/F per candidate (direction, rough magnitude in Overall, confidence, and the
   assumptions; say "unknown" rather than invent numbers)
7. Deadline risk per candidate (against 10/22, 11/2 freeze, 11/4 final)
8. Verdict recommendation per candidate (<= ceiling) with one-line reason
9. Open questions for the human
Label every claim VERIFIED / UNVERIFIED / ESTIMATE. Do not invent numbers.
