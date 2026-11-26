# Production schedule (final submission) — draft 2026-10-09

Deadline: **11/5 23:59 UTC = 11/6 08:59 JST**. Target: **final submission complete by 11/4 (JST)**,
11/5 kept as buffer for one resubmission only.

Pipeline: `scripts/production/run_pipeline.py` (+ `render_contexts.py`), config
`configs/production.yaml`, prep/submit `scripts/production/prep_and_submit.sh`. Runs in a separate
worktree (`/home/user/vcc_rehearsal`, or a fresh one) so it can never overwrite the verification
base's files in the main repo.

Stage timings below are filled in from the rehearsal run (item (d)); until then they are blank.

| stage | what | measured time |
|---|---|---|
| setup + preflight | worktree layout, manifest/disk/input checks | ~1 s |
| pairs | promoter + 2-50kb pair tables | (rehearsal) |
| dmat | D-matrix builder × 2 (pc1e5, pc3e5 vote-agree) | (rehearsal) |
| prom + nb50 | promoter override, neighbour cap | (rehearsal) |
| render | 3 contexts, 2 renders each (calibration at m=1, final at the derived m; m_policy calibrate_b_claim), gates | (rehearsal) |
| prep | `vcc prep` (~61 GiB estimate, completes via swap on this box) | ~20 min (10/8) |
| submit upload | 3.9 GB | ~10–15 min (10/8) |

## Calendar

| date (JST) | step | done when |
|---|---|---|
| 10/9 | Slot B build/prep on とき315号; pipeline code; worktree smoke (setup/preflight ok) | — |
| 10/10–10/12 | (d) full clean run in the worktree, timed; `compare` stage vs stored intermediates; fix what breaks | manifest status ok |
| **10/13 evening** | report (a)–(d) to the advisor | — |
| 10/15 | reproduction rehearsal: fresh worktree, one command, prep (submission of the rehearsal output only if the advisor wants a slot spent on it) | prep sha256 recorded |
| **10/22** | final data released. Same day: `vcc datasets download controls` (or whatever the release names), unzip into a new controls dir, set `controls_source` in the config, run `setup,preflight` | preflight ok, or a list of broken assumptions |
| 10/22–10/23 | if preflight passes: full pipeline → prep → **first final-panel submission** (safety net). If it fails (e.g. per-context target lists, cell count ≠ 400): fix code, re-run rehearsal on the val panel to confirm nothing else moved, then run | first entry published |
| 10/24–11/1 | single-variable experiments on the final panel, one per slot, ledger as now | — |
| 11/2 | freeze code + config (tag the commit) | git tag |
| 11/3 | clean rebuild from the frozen tag in a fresh worktree; prep | sha256 recorded |
| **11/4** | final submission; confirm `published` with `vcc status`; record entry, sha256, scores | done |
| 11/5 | buffer: resubmit only if 11/4 failed | — |

## Known risks / open points

- **Final-panel format may differ** from the val panel (per-context target lists, different counts).
  preflight stops on any mismatch; the render code assumes one shared target list and 400 cells.
- **How the final entry is selected is not confirmed.** Status JSON has `is_final: false` and the CLI
  has no "finalize" command; check the official rules before 10/22.
- **Account**: とき315号 went to a different account (team "Toshi") than earlier entries. Confirm which
  account the final must come from before 10/22.
- **Daily submission allowance**: `vcc submit` pre-checks it; plan experiments around it.
- Memory: render and prep each need most of the 25 GB box (+ swap). Never run two heavy jobs at once.
- `cpm_d_suffix` decision (B/C neighbour cap on the CPM side) — see configs/production.yaml.
