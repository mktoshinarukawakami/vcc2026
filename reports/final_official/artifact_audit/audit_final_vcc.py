"""Independent audit of the final Safe .vcc (untracked run tooling; never submits).

1. .vcc SHA-256 == sidecar == prep record; tar members exactly {meta.json, pred.h5ad.zst}; meta.json matches the spec
   (contexts, n_obs, n_vars) and the validated stored-entry count.
2. Stream-decompress pred.h5ad.zst (vcc-cli's own zstandard) to a temp file on the candidate disk.
3. Scan the decoded file with the production scanner (vcc2026.production.output_validation.scan) and require the
   semantic SHA-256 and all 900 per-block SHA-256s to equal the validated prediction's (output_validation.json,
   block_hashes.tsv); var order = gene axis; no negative / non-integer / NaN / Inf values.
4. On PASS: delete the decoded temp file, freeze the .vcc and its sidecars (0444), write AUDIT.json (create-only).
Usage: python audit_final_vcc.py <attempt-name>
"""
import hashlib
import json
import subprocess
import sys
import tarfile
import time
from pathlib import Path

import pandas as pd

F = Path("/home/user/vcc_final_official")
RUN = F / "data/interim/production_runs/official_final_safe_v1"
VCC = RUN / "prep/prediction.vcc"
CLI_PY = Path("/home/user/.local/share/uv/tools/vcc-cli/bin/python")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(F / "src"))
from vcc2026.production.output_validation import scan  # noqa: E402
from vcc2026.production.spec import NormalizedSubmissionSpec  # noqa: E402

DECODE = '''import sys, tarfile, hashlib, zstandard
vcc, out = sys.argv[1], sys.argv[2]
h = hashlib.sha256()
with tarfile.open(vcc) as t:
    m = t.getmember("pred.h5ad.zst")
    src = t.extractfile(m)
    with open(out, "xb") as f, zstandard.ZstdDecompressor().stream_reader(src) as r:
        while True:
            b = r.read(8 << 20)
            if not b:
                break
            h.update(b); f.write(b)
print(h.hexdigest())
'''


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(8 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    attempt = HERE / sys.argv[1]
    attempt.mkdir(parents=False, exist_ok=False)
    t0 = time.time()
    res = dict(vcc=str(VCC), started=time.strftime("%Y-%m-%dT%H:%M:%S%z"), checks={})
    c = res["checks"]
    state = json.loads((F / "reports/final_official/safe_build/build_state.json").read_text())
    spec = NormalizedSubmissionSpec.load(F / "reports/final_official/safe_build/normalized_spec.json")
    ov = json.loads((RUN / "output_validation.json").read_text())
    rec = json.loads(Path(f"{VCC}.record.json").read_text())
    digest = sha(VCC)
    res.update(vcc_sha256=digest, vcc_bytes=VCC.stat().st_size)
    c["sha_sidecar_record_state"] = (digest == Path(f"{VCC}.sha256").read_text().strip() == rec["vcc_sha256"]
                                     == state["steps"]["J"]["vcc_sha256"])
    c["record_input_is_validated_prediction"] = rec["input_h5ad_sha256"] == ov["prediction_sha256"]
    with tarfile.open(VCC) as t:
        names = sorted(m.name for m in t.getmembers())
        meta = json.loads(t.extractfile("meta.json").read())
    res.update(tar_members=names, meta=meta)
    c["tar_members"] = names == ["meta.json", "pred.h5ad.zst"]
    c["meta_matches_spec"] = (meta.get("contexts") == spec.context_ids and meta.get("n_obs") == ov["shape"][0]
                              and meta.get("n_vars") == ov["shape"][1] and meta.get("nnz") == ov["stored_entries"]
                              and meta.get("cli_version") == "0.3.0")
    tmp = RUN / "artifact_audit_tmp" / attempt.name
    tmp.mkdir(parents=True, exist_ok=False)
    decoded = tmp / "decoded.h5ad"
    p = subprocess.run([str(CLI_PY), "-I", "-c", DECODE, str(VCC), str(decoded)], capture_output=True, text=True)
    c["decode_ok"] = p.returncode == 0
    res["decoded_sha256"] = p.stdout.strip()
    res["decode_stderr"] = p.stderr[-2000:]
    if c["decode_ok"]:
        sc = scan(decoded)
        bh = pd.read_csv(RUN / "block_hashes.tsv", sep="\t")
        got = {(b["context"], b["target"]): b["sha256"] for b in sc["blocks"]}
        c["semantic_sha256_equal"] = sc["semantic_sha256"] == ov["semantic_sha256"]
        c["all_blocks_equal"] = (len(got) == len(bh) == 900 and
                                 all(got.get((cx, tg)) == h for cx, tg, h in zip(bh.context, bh.target, bh.sha256)))
        c["var_order_equals_gene_axis"] = sc["var_names"] == spec.genes
        c["shape_equal"] = sc["shape"] == ov["shape"]
        c["stored_entries_equal"] = sc["stored_entries"] == ov["stored_entries"]
        c["values_clean"] = sc["negative_values"] == sc["non_integer_values"] == sc["nan_values"] == sc["inf_values"] == 0
        res.update(decoded_semantic_sha256=sc["semantic_sha256"], decoded_x_dtype=sc["x_dtype"],
                   decoded_blocks=len(sc["blocks"]))
    res["status"] = "PASS" if all(c.values()) else "FAIL"
    if res["status"] == "PASS":
        decoded.unlink()
        tmp.rmdir()
        for q in (VCC, Path(f"{VCC}.sha256"), Path(f"{VCC}.record.json")):
            q.chmod(0o444)
        res["frozen"] = [str(VCC), f"{VCC}.sha256", f"{VCC}.record.json"]
        res["post_freeze_vcc_sha256"] = sha(VCC)
        res["artifact_status"] = "SAFE_FINAL_ARTIFACT_FROZEN_READY_FOR_HUMAN_APPROVAL"
    else:
        res["decoded_kept_for_review"] = str(decoded) if decoded.exists() else None
    res.update(seconds=round(time.time() - t0, 1), finished=time.strftime("%Y-%m-%dT%H:%M:%S%z"))
    with (attempt / "AUDIT.json").open("x") as f:
        json.dump(res, f, indent=1)
    (attempt / "AUDIT.json").chmod(0o444)
    print(json.dumps({k: res[k] for k in ("status", "vcc_sha256", "seconds")} | {"checks": c}))
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
