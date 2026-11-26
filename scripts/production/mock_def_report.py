"""Assemble reports/mock_def/* after the mock D/E/F rehearsal (step L). Read-only on every artifact.

Writes: dmat_manifest.json, source_coverage.tsv, neighbor_pairs.tsv, calibration_{D,E,F}.json (+ .result.json),
resolved_submission_spec.json, render_manifest.json, block_hashes.tsv, output_validation.{md,json},
prep_dry_run.log, prep_report.{md,json}, resource_usage.tsv, artifact_hashes.tsv, summary.json.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))
from mock_def_rehearsal import CACHE, REP, RUN_DIR, SPEC, STATE  # noqa: E402
from vcc2026.production.spec import NormalizedSubmissionSpec, sha256_file  # noqa: E402


def meta_of(d: Path) -> dict:
    return json.loads((d / "metadata.json").read_text())


def main() -> int:
    st = json.loads(STATE.read_text())
    spec = NormalizedSubmissionSpec.load(SPEC)
    man = json.loads((RUN_DIR / "manifest.json").read_text())
    # D build manifest
    dm = dict(spec_sha256=spec.spec_sha256, cache_root=str(CACHE), plan_keys=man["plan_keys"], nodes={})
    for c, nodes in man["plan_keys"].items():
        dm["nodes"][c] = {}
        for node, key in nodes.items():
            stage = node.split("_")[0] if node.startswith(("dmat", "prom")) else node
            d = CACHE / stage / key
            m = meta_of(d) if (d / "metadata.json").exists() else None
            dm["nodes"][c][node] = dict(key=key, files={k: v["sha256"] for k, v in (m or {}).get("files", {}).items()},
                                        provenance=(m or {}).get("provenance"), created=(m or {}).get("created"),
                                        components=(m or {}).get("components"))
    (REP / "dmat_manifest.json").write_text(json.dumps(dm, indent=1))
    shutil.copy(RUN_DIR / "preflight" / "final_source_coverage.tsv", REP / "source_coverage.tsv")
    rows = []
    for c, nodes in man["plan_keys"].items():
        pd_ = CACHE / "pairs" / nodes["pairs"]
        g = pd.read_csv(pd_ / "pairs_2_50kb_gated.csv")
        p = pd.read_csv(pd_ / "promoter_pairs_gated.csv")
        prov = dm["nodes"][c]["nb50"]["provenance"] or {}
        rows.append(dict(context=c, promoter_pairs=len(p), promoter_gate_pass=int(p.orion_gate_pass.sum()),
                         pairs_2_50kb_candidates=len(pd.read_csv(pd_ / "pairs_2_50kb.csv")), pairs_2_50kb_on_axis=len(g),
                         pairs_2_50kb_gated=int(g.gate.sum()), cpm_capped=prov.get("cpm_capped"),
                         pb_capped=prov.get("pb_capped"), cpm_cap_applied=prov.get("cpm_cap_applied"),
                         neighbor_policy=prov.get("neighbor_policy"),
                         pairs_table_sha256=dm["nodes"][c]["pairs"]["files"].get("pairs_2_50kb_gated.csv"),
                         promoter_table_sha256=dm["nodes"][c]["pairs"]["files"].get("promoter_pairs_gated.csv")))
    pd.DataFrame(rows).to_csv(REP / "neighbor_pairs.tsv", sep="\t", index=False)
    for c in spec.context_ids:
        for suf in (".json", ".result.json"):
            src = RUN_DIR / f"calibration_{c}{suf}"
            if src.exists():
                shutil.copy(src, REP / src.name)
    for n in ("resolved_submission_spec.json", "block_hashes.tsv", "output_validation.json", "output_validation.md"):
        if (RUN_DIR / n).exists():
            shutil.copy(RUN_DIR / n, REP / n)
    # render manifest
    rm = dict(prediction=str(RUN_DIR / "prediction.h5ad"),
              prediction_sha256=(RUN_DIR / "prediction.sha256").read_text().strip(),
              concat=json.loads((RUN_DIR / "prediction.concat.json").read_text()),
              seed_map_sha256=sha256_file(RUN_DIR / "seed_map.tsv"), parts={})
    for c in spec.context_ids:
        rk = json.loads((RUN_DIR / f"part_{c}.render_key.json").read_text())
        met = json.loads((RUN_DIR / f"part_{c}.metrics.json").read_text())
        rm["parts"][c] = dict(sha256=(RUN_DIR / f"part_{c}.sha256").read_text().strip(), render_key=rk,
                              metrics=met["final"], m_mode=met["m_mode"],
                              calibration_artifact_sha256=met["calibration_artifact_sha256"])
    (REP / "render_manifest.json").write_text(json.dumps(rm, indent=1, default=str))
    # prep
    out_dir = RUN_DIR / "mock_only"
    vcc = out_dir / "prediction.vcc"
    dry = Path(f"{vcc}.dry_run.log")
    if dry.exists():
        shutil.copy(dry, REP / "prep_dry_run.log")
    prep = dict(vcc=str(vcc), exists=vcc.exists())
    if vcc.exists():
        rec = json.loads(Path(f"{vcc}.record.json").read_text())
        log = Path(f"{vcc}.prep.log").read_text()
        prep.update(sha256=sha256_file(vcc), recorded_sha256=Path(f"{vcc}.sha256").read_text().strip(), bytes=vcc.stat().st_size,
                    record=rec, mock_metadata=json.loads((out_dir / "mock_metadata.json").read_text()),
                    vcc_version=subprocess.run(["vcc", "--version"], capture_output=True, text=True).stdout.strip().splitlines(),
                    log_lines=[l for l in log.splitlines() if l.strip()][-60:])
        shutil.copy(Path(f"{vcc}.prep.log"), REP / "prep.log")
    (REP / "prep_report.json").write_text(json.dumps(prep, indent=1, default=str))
    L = ["# Mock prep (local only; never submitted)", "", f"- .vcc `{vcc}` exists {prep['exists']}"]
    if vcc.exists():
        L += [f"- sha256 `{prep['sha256']}` (record `{prep['recorded_sha256']}`), {prep['bytes']} bytes",
              f"- mock metadata {json.dumps(prep['mock_metadata'])}", f"- vcc {prep['vcc_version']}",
              f"- prep contexts {rec.get('prep_contexts')}, cells per pert {rec.get('prep_cells_per_pert')}, gene dim "
              f"{rec.get('prep_gene_dim')}, prep seconds {rec.get('prep_seconds')}", "", "## prep log (tail)", "```"]
        L += prep["log_lines"] + ["```"]
    (REP / "prep_report.md").write_text("\n".join(L) + "\n")
    # resources
    rr = []
    for r in st["resources"]:
        rr.append(dict(invocation=r["label"], stage="(runner process)", unit=r["unit"], rc=r["rc"], seconds=r["seconds"],
                       memory_peak_gib=r.get("memory_peak_gib"), swap_peak_gib=r.get("swap_peak_gib"), oom=r.get("oom")))
        for s in r.get("steps", []):
            for x in s.get("subprocess_steps", []):
                rr.append(dict(invocation=r["label"], stage=s["stage"], unit=x.get("unit"), rc=x.get("rc"),
                               seconds=x.get("seconds"), memory_peak_gib=x.get("memory_peak_gib"),
                               swap_peak_gib=x.get("swap_peak_gib"), oom=x.get("oom")))
            rr.append(dict(invocation=r["label"], stage=f"{s['stage']} (stage total)", unit=None, rc=None,
                           seconds=s.get("seconds"), memory_peak_gib=s.get("maxrss_gib"), swap_peak_gib=None, oom=None))
    pd.DataFrame(rr).to_csv(REP / "resource_usage.tsv", sep="\t", index=False)
    # artifact hashes
    ah = []
    for base, tag in ((CACHE, "cache"), (RUN_DIR, "run")):
        for p in sorted(base.rglob("*")):
            if p.is_file() and not str(p.relative_to(base)).startswith("logs/"):
                ah.append(dict(path=f"{tag}/{p.relative_to(base)}", bytes=p.stat().st_size, sha256=sha256_file(p)))
    pd.DataFrame(ah).to_csv(REP / "artifact_hashes.tsv", sep="\t", index=False)
    print(f"wrote {REP}: {len(ah)} artifact hashes, {len(rr)} resource rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
