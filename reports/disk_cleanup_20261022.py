"""Disk cleanup approved by the user on 2026-10-22 ("AとBを削除"). Run: python3 /home/user/vcc/reports/disk_cleanup_20261022.py

Deletes exactly 19 listed files (no globs, no directories). It writes the manifest
reports/disk_cleanup_20261022.json BEFORE deleting anything. Pass --dry-run to only list the files.
"""
import datetime as dt
import json
import os
import shutil
import sys
from pathlib import Path

W = "/home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard"
I = "/home/user/vcc/data/interim"
R = "/home/user/vcc_rehearsal/data/interim/production_runs/rehearsal1"
X = I + "/vcc_submission_v11_topline_ratio_r3-1-1_nostruct_shrink0.6_zramp_clip1_pc100000_prom_dualmoment_pbamp0.2_pbanti0.75_pbvoteagree-punchnorm1.15"
A = ([f"{W}/uniform_cap_only_v1/part_{c}.h5ad" for c in "ABC"] + [f"{W}/calibrated_m_v1/part_{c}.h5ad" for c in "ABC"]
     + [f"{I}/production_runs/mock_def_full/part_{c}.h5ad" for c in "DEF"] + [f"{R}/part_{c}.h5ad" for c in "ABC"])
B = [f"{X}_tokis315-exprgain-a05/prediction_v11_topline.h5ad", f"{X}_tokis315-exprgain-a05/pred_tokis315_exprgain_a05.vcc",
     f"{X}_tokis315-slotB-w2/prediction_v11_topline.h5ad", f"{X}_tokis315-slotB-w2/pred_tokis315_slotB_w2.vcc",
     f"{R}/prediction.h5ad", f"{W}/uniform_cap_only_v1/prediction.h5ad", f"{W}/uniform_cap_only_v1/uniform_cap_only_v1.vcc"]
MANIFEST = Path("/home/user/vcc/reports/disk_cleanup_20261022.json")


def main():
    dry = "--dry-run" in sys.argv[1:]
    rows = []
    for tier, files in (("A_parts_concatenated_into_kept_prediction", A), ("B_scored_rerenderable_unreferenced", B)):
        for f in files:
            p = Path(f)
            if not p.is_file() or p.is_symlink():
                sys.exit(f"STOP: missing or not a regular file: {f}")
            st = p.stat()
            side = None
            for cand in (Path(f + ".sha256"), p.with_suffix(".sha256")):
                if cand.is_file():
                    side = cand.read_text().split()[0]
                    break
            rows.append(dict(tier=tier, path=f, bytes=st.st_size, sidecar_sha256=side,
                             mtime=dt.datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds")))
    total = sum(r["bytes"] for r in rows)
    for r in rows:
        print(f"{r['bytes'] / 2**30:6.1f}G  {r['path']}")
    print(f"total {len(rows)} files, {total / 2**30:.1f} GiB")
    if dry:
        return
    if MANIFEST.exists():
        sys.exit("STOP: manifest already exists (already run?)")
    before = shutil.disk_usage("/").free
    man = dict(schema="disk_cleanup/1", approved_by="user 2026-10-22: 'AとBを削除'",
               utc=dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), total_bytes=total, files=rows,
               free_bytes_before=before, status="MANIFEST_WRITTEN_BEFORE_DELETE",
               kept=["toki315 build (compat baseline)", "code-referenced old builds", "production-valcheck-v1 artifacts",
                     "mock_def_full prediction.h5ad", "calibrated_m_v1 prediction.h5ad + .vcc", "data/raw",
                     "eval_bundle_v2", "pulmonary_vascular_remodeling*"])
    MANIFEST.write_text(json.dumps(man, indent=1, ensure_ascii=False))
    for r in rows:
        os.remove(r["path"])
    after = shutil.disk_usage("/").free
    man.update(status="DELETED", deleted_count=len(rows), free_bytes_after=after)
    MANIFEST.write_text(json.dumps(man, indent=1, ensure_ascii=False))
    MANIFEST.chmod(0o444)
    print(f"deleted {len(rows)} files; free {before / 2**30:.0f} -> {after / 2**30:.0f} GiB")


if __name__ == "__main__":
    main()
