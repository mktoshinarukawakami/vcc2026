"""Lock file for the frozen toki315 baseline artifacts: baselines/toki315/baseline_artifacts.lock.json.

`--write` creates the lock and refuses if it already exists (it is never overwritten). `--check` re-hashes every
locked file and exits 1 on any difference. Baseline files are only read.

Source of truth for validation parity is the DOWNSTREAM render D actually consumed by the toki315 render
(CPM: A `_prom_nb50`, B/C `_prom`; PB: `v11_D_pb_{c}_nb50`). The raw PB D was rebuilt in place on 2026-10-03,
after toki315's PB promoter D (2026-10-01) was made from the previous raw. It is recorded for diagnostics only.
Its drift is a floating-point difference and is never a reproduction claim.

Usage: python scripts/production/baseline_lock.py --write | --check
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))
from validation_compat import BASE_PRED, BASE_REC, MAIN, REC  # noqa: E402

LOCK = ROOT / "baselines" / "toki315" / "baseline_artifacts.lock.json"
INTERIM = MAIN / "data" / "interim"
CPM_PROM = "v11_D_final_{c}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom.npy"
PB_RAW = "v11_D_final_{c}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc300000_voteagree0.5.npy"
CPM_NB50_UNUSED = "v11_D_final_{c}_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_nb50.npy"
PAIRS_2_50 = MAIN / "reports" / "neighbour_pairs_2_50kb_gated.csv"
PAIRS_PROM = MAIN / "reports" / "promoter_neighbour_pairs.csv"
BASELINE_GIT = "9a6defb657d60e559bb51cff22b539dbdca50754"
D_BUILDER_SOURCES = ["data/processed/orion/pseudobulk.parquet", "data/interim/replogle_k562_gwps_bulk_shrinkable.parquet",
                     "data/interim/replogle_k562_gwps_bulk_delta.parquet",
                     "data/interim/replogle_k562_gwps_bulk_ntc_cpm_axis.npy", "reports/pds_topline_weights_official.json"]
SLOT_A_PRED = ("data/interim/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_"
               "dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15_slotA-k200-m-perctx/prediction_v11_topline.h5ad")


def fileinfo(p: Path) -> dict:
    from vcc2026.production.spec import sha256_file
    st = os.stat(p)
    birth = subprocess.run(["stat", "-c", "%W", str(p)], capture_output=True, text=True).stdout.strip()
    fmt = lambda t: time.strftime("%Y-%m-%dT%H:%M:%S%z", time.localtime(t))  # noqa: E731
    return dict(path=str(Path(p).resolve()), sha256=sha256_file(p), bytes=st.st_size,
                created=fmt(int(birth)) if birth.isdigit() and int(birth) > 0 else None, modified=fmt(st.st_mtime))


def build() -> dict:
    import yaml
    from vcc2026.production.adapters import validation_abc_spec
    from vcc2026.production.spec import list_sha256
    spec = validation_abc_spec(ROOT)
    targets = list(spec.contexts[0].targets)
    assert all(list(cs.targets) == targets for cs in spec.contexts)
    gene_sha = list_sha256(spec.genes)
    cfg = yaml.safe_load((ROOT / "configs" / "production.yaml").read_text())
    assert gene_sha == cfg["calibration"]["gene_axis_sha256"]
    sem = json.loads((BASE_REC / "semantic_hash.json").read_text())["semantic_sha256"]
    conf = (BASE_REC / "baseline_config_sha256.txt").read_text().split()
    ctx = spec.context_ids
    drift = json.loads((ROOT / "reports" / "final_spec" / "validation_compat.json").read_text())["pb_exact_input_check"]
    lock = {
        "schema": "baseline_artifacts_lock/1",
        "baseline": "toki315_20261013",
        "model_name": "とき315号",
        "baseline_git_sha": BASELINE_GIT,
        "baseline_config_sha256": conf[0],
        "baseline_config_sha256_definition": " ".join(conf[1:]),
        "baseline_record_dir": str(BASE_REC),
        "toki315_semantic_sha256": sem,
        "toki315_prediction": fileinfo(BASE_PRED),
        "validation_spec_sha256": spec.spec_sha256,
        "target_list_sha256": list_sha256(targets),
        "target_list_sha256_definition": "sha256 of the 300 validation targets in spec order, newline-joined UTF-8 (same list in A, B, C)",
        "gene_axis_sha256": gene_sha,
        "gene_axis_sha256_definition": "sha256 of the 18533 gene names in gene_names.csv order, newline-joined UTF-8",
        "gene_names_csv": fileinfo(MAIN / "data" / "external" / "vcc_2026_controls" / "gene_names.csv"),
        "controls": {c: fileinfo(ROOT / spec.context(c).control_file) for c in ctx},
        "source_of_truth_for_validation_parity": (
            "frozen downstream render D (frozen_cpm_render_D + frozen_pb_render_D below). Validation parity is judged "
            "on these files only; the raw PB D is not a parity input."),
        "frozen_cpm_render_D": {c: dict(fileinfo(INTERIM / REC["cpm_render"][c]),
                                        neighbor_2_50kb_cap_applied=c == "A") for c in ctx},
        "frozen_pb_render_D": {c: fileinfo(INTERIM / REC["pb_render"][c]) for c in ctx},
        "downstream_pb_inputs": {
            "definition": "pb render D = cap_2_50kb( rescale( anti_share(pb_prom, 0.75), 1.15 x norm(anti_share(cpm_prom, 0.75)) ) )",
            "pb_prom": {c: fileinfo(INTERIM / REC["pb_prom"][c]) for c in ctx},
            "cpm_prom": {c: (dict(same_file_as=f"frozen_cpm_render_D.{c}", path_ref=str((INTERIM / CPM_PROM.format(c=c)).resolve()))
                             if CPM_PROM.format(c=c) == REC["cpm_render"][c] else fileinfo(INTERIM / CPM_PROM.format(c=c)))
                         for c in ctx},
            "pairs_2_50kb_gated": fileinfo(PAIRS_2_50),
            "promoter_pairs": fileinfo(PAIRS_PROM),
            "reproduction_check": "pb_final(frozen pb_prom, frozen cpm_prom, gated 2-50kb pairs) == frozen pb render D, byte for "
                                  "byte, all contexts (reports/final_spec/validation_compat.json pb_exact_input_check)",
        },
        "raw_pb_D_diagnostic_only": {
            "files": {c: fileinfo(INTERIM / PB_RAW.format(c=c)) for c in ctx},
            "rebuilt_in_place": "2026-10-03 (modified time above; created 2026-10-01). toki315's pb_prom (2026-10-01) was made "
                                "from the PREVIOUS raw file, which no longer exists",
            "max_abs_diff_promoter_override_of_current_raw_vs_frozen_pb_prom": {c: drift[c]["raw_drift_max_abs"] for c in ctx},
            "status": "diagnostic only: floating-point drift of a rebuild (~1.4e-14 at most). This is NOT an exact reproduction "
                      "and must never be reported as one. Never used for validation parity.",
        },
        "not_used_by_toki315_render": {
            "cpm_prom_nb50_B_C": {c: fileinfo(INTERIM / CPM_NB50_UNUSED.format(c=c)) for c in ctx if c != "A"},
            "note": "B/C CPM D with the 2-50kb cap exist (2026-10-05) but toki315 rendered B/C from the uncapped _prom files",
        },
        "validation_inputs": {n: fileinfo(MAIN / "data" / "external" / "vcc_2026_controls" / n)
                              for n in ("manifest.json", "pert_counts.csv")},
        "d_builder_sources": {Path(r).name: fileinfo(MAIN / r) for r in D_BUILDER_SOURCES},
        "toki315_submission_vcc": fileinfo(BASE_PRED.parent / "pred_mctx_b095_k200.vcc"),
        "render_provenance_slotA_prediction": dict(
            fileinfo(MAIN / SLOT_A_PRED),
            note="Slot A run (start state of toki315 context A rows, see baseline.yaml render_provenance)"),
        "do_not_modify": "every path in this lock is read-only for all pipelines; the lock itself is never regenerated in place",
    }
    lock["baseline_record_reconciliation"] = reconcile(lock)
    return lock


def reconcile(lock: dict) -> dict:
    """Every input file of the baseline record (inputs_sha256.csv) must be locked or listed in excluded_from_lock."""
    import csv
    with open(BASE_REC / "inputs_sha256.csv") as f:
        rec = [r for r in csv.DictReader(f) if r["role"] == "input"]
    locked = {str(Path(x["path"]).resolve()): x["sha256"] for x in locked_files(lock)}
    excluded = []          # (path, sha256, reason) for record files that are not baseline artifacts; none at present
    rows, missing = [], []
    for r in rec:
        p = str(Path(r["path"]).resolve())
        if p in locked:
            rows.append(dict(path=p, record_sha256=r["sha256"], lock_sha256=locked[p], equal=locked[p] == r["sha256"]))
        elif not any(e["path"] == p for e in excluded):
            missing.append(p)
    extra = sorted(set(locked) - {str(Path(r["path"]).resolve()) for r in rec})
    return dict(record_input_files=len(rec), locked_from_record=len(rows), excluded_from_lock=excluded,
                record_files_neither_locked_nor_excluded=missing,
                record_hashes_all_equal=all(x["equal"] for x in rows),
                unique_locked_files=len(locked), locked_not_in_record=extra,
                locked_not_in_record_reason="locked in addition to the record: the CPM promoter D of A (pb-side norm "
                                            "reference), the raw PB D (diagnostic only), and the B/C capped CPM D that "
                                            "toki315 did not use")


def locked_files(lock: dict) -> list[dict]:
    out = []

    def walk(x):
        if isinstance(x, dict):
            if "path" in x and "sha256" in x:
                out.append(x)
            else:
                for v in x.values():
                    walk(v)
    walk(lock)
    return out


def main() -> int:
    from vcc2026.production.spec import sha256_file
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", action="store_true")
    g.add_argument("--check", action="store_true")
    a = ap.parse_args()
    if a.write:
        if LOCK.exists():
            print(f"{LOCK} exists; never overwritten", flush=True)
            return 1
        LOCK.parent.mkdir(parents=True, exist_ok=True)
        lock = build()
        rc_ = lock["baseline_record_reconciliation"]
        if rc_["record_files_neither_locked_nor_excluded"] or not rc_["record_hashes_all_equal"]:
            print(f"baseline record not reconciled: {json.dumps(rc_, indent=1)}", flush=True)
            return 1
        LOCK.write_text(json.dumps(lock, indent=1, ensure_ascii=False) + "\n")
        print(f"wrote {LOCK} ({len(locked_files(lock))} files) sha256 {sha256_file(LOCK)}", flush=True)
        return 0
    lock = json.loads(LOCK.read_text())
    bad = [f["path"] for f in locked_files(lock) if not Path(f["path"]).exists() or sha256_file(Path(f["path"])) != f["sha256"]]
    print(f"{len(locked_files(lock))} locked files; changed or missing: {bad or 'none'}", flush=True)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
