# Reproduction rehearsal 1: report on (a)-(d) — 2026-10-10

Run: `scripts/production/run_pipeline.py --root /home/user/vcc_rehearsal --config configs/production.yaml
--run-id rehearsal1` in a separate git worktree (so the verification base's intermediates in the main repo can't
be overwritten). Manifest: `/home/user/vcc_rehearsal/data/interim/production_runs/rehearsal1/manifest.json`.
**Status: ok** (all stages through `compare`).

## (a) Independent RNG per context

- `render_contexts.py`: `SeedSequence(111101).spawn(3)` → A/B/C, each child spawns (render, collapse). A
  context's stream does not depend on whether any other context was rendered in the same process.
- Verified: B's stream drawn alone equals B's stream drawn after A (`np.random.SeedSequence` check, 10/9).
- The m rule's Render 2 (not needed this run) re-creates the generator from the same child seed.
- The verification base (とき315号) keeps the old sequential + replay rule; its sha256 is unchanged.
- Rehearsal render results (all on render 1, B/claim within 1% of 0.95):

| context | m | B (rehearsal) | B (とき315号) | B/claim | diff-cos median / min | <0.9 |
|---|---|---|---|---|---|---|
| A | 1.54 | 0.222630 | 0.222632 | 0.9524 | 0.99999 / 0.9992 | 0 |
| B | 1.595 | 0.225804 | 0.225805 | 0.9505 | 0.99999 / 0.9989 | 0 |
| C | 1.6607 | 0.250741 | 0.250743 | 0.9501 | 0.99999 / 0.9996 | 0 |

The rehearsal prediction is NOT expected to equal とき315号 byte-for-byte: different RNG scheme, and the
config uses `_nb50` CPM D in all contexts (とき315号 used the uncapped file in B/C). sha256 of
`prediction.h5ad`: `c17516937d623d4cca9074ff508252a2961413d0183b8830d955ea97d4795138`.

## (b) prep + submit in one script

`scripts/production/prep_and_submit.sh` (nohup + disown, foreground polling every 30 s, TMPDIR on the large disk,
free-disk check, sha256 + record JSON after prep, sha256 re-check before upload, `vcc whoami` check, token only from
the environment, never `-d`). Exercised for real on 10/9 (キムライプ): prep 47 min (heavy swap), upload 12.5 min,
entry recorded in `<build dir>/pred_tokis315_slotB_w2.vcc.record.json`. Not re-run on the rehearsal output (would
compete with the expression-gain build; prep path already proven).

## (c) Gates stop the run

- Render gates (`render_contexts.check_gates`): B/claim ≤ 1.0, diff-cos median ≥ 0.98, ≤ 10 targets < 0.9,
  collapse preserves pb column sums, no negative counts. Each failure path tested with synthetic metrics on
  2026-10-10 — every one raises and stops (exit 2, the context's part file is not written).
- Orchestrator: preflight (manifest contexts / 400 cells / gene count / one shared target list / ≥ 80 GB free),
  expected-output checks after every D-matrix stage, any non-zero exit stops the pipeline. Exercised for real
  in this rehearsal: the first launch stopped at `pairs` on a missing `data/processed/` (see failures).

## (d) Clean one-shot run, timed

Worktree from git HEAD; `data/raw`, `data/processed`, `data/external` linked read-only; `data/interim` linked
EXCEPT every panel-derived file (D matrices, build dirs, logs), which must be regenerated.

| stage | wall time |
|---|---|
| setup + preflight | ~1 s |
| pairs (promoter + 2-50 kb tables) | 170 s |
| dmat_cpm (D builder, pc1e5) | 9,596 s (2 h 40 m) |
| dmat_pb (D builder, pc3e5 vote-agree) | 11,075 s (3 h 05 m) |
| prom | 3 s |
| nb50 | 47 s |
| render (3 contexts × 1 render, gates, DE for n_pred) | 3,680 s (1 h 01 m) |
| compare | 14 s |
| **total compute** | **~6 h 50 m** |
| + prep (measured 10/8–10/9: 21–47 min) + upload (10–13 min) | **~7.5–8 h end to end** |

z-ramp (inside both D builds, ~60 min per context) is ~85% of the time. `scripts/zramp_fast.py` exists but is
only equivalent "to sampling noise", not bit-identical, so it was not used.

### Reproducibility (`compare` stage, vs the main repo's stored intermediates)

- All 18 D-matrix files (6 per context: pc1e5, pc1e5_prom, pc3e5_voteagree0.5, its _prom, pc1e5_prom_nb50,
  pb_nb50): same shape, max |diff| ≤ 1.2e-14 (floating-point level; not byte-identical).
- `reports/neighbour_pairs_2_50kb.csv` and `_gated.csv`: byte-identical. `promoter_neighbour_pairs.csv`: identical
  in every column the override uses; the diagnostic `cur_delta_postvote` differs by ≤ 2e-15.

## Failures found and fixed

1. Worktree copy of the orchestrator resolved the "main repo" to itself → locate it via git's common dir.
2. `pairs` stopped: `data/processed/` (per-dataset source pseudobulk) was not linked → added to setup (read-only).
3. Host restart overnight (10/9–10/10) killed `dmat` after > 70 min with nothing saved → resume support:
   manifest kept across restarts, sha256 of each stage's outputs recorded, `--resume` skips verified stages,
   `dmat` split into `dmat_cpm` / `dmat_pb`. Resumed run reused `pairs` after a manual integrity check.
4. Stage logs sat silent for 40+ min (block-buffered stdout) → `PYTHONUNBUFFERED=1` for every stage.

## Open points for production

- The final panel's format (per-context target lists, cell count) is unknown; preflight stops if it differs.
- How the final entry is selected (status shows `is_final: false`, no CLI command) — check the rules.
- Which account the final must come from (とき315号/キムライプ went to team "Toshi").
- `cpm_d_suffix`: `_nb50` everywhere (current config) vs mirroring とき315号's B/C — user decision.
- A ~7 h compute chain means a single overnight run; a host restart costs at most one stage with `--resume`.
