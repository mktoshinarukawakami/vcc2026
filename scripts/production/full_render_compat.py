"""Item 1 full-panel full-render compatibility vs toki315, from the FROZEN downstream D artifacts only.

Phase `render`:
  * checks every frozen input of the baseline record (inputs_sha256.csv) before anything runs
  * writes the artifacts JSON: CPM render D = A `_prom_nb50`, B/C `_prom`; PB render D = `v11_D_pb_{c}_nb50`;
    rows = the validation target list. The raw PB D (`..._pc300000_voteagree0.5.npy`, rebuilt 2026-10-03)
    is never referenced.
  * runs render_contexts.py on the full panel: validation_abc spec, legacy_toki315_v0 seeds, --fixed-m
    (the spec's m_initial = toki315's explicit m)

Phase `compare`: one streaming pass per file yields the semantic SHA-256 (same definition as
vcc_exp/scripts/semantic_hash.py; checked by reproducing the recorded baseline value), a SHA-256 per
(context, target) block, and per-block count totals. It then compares the obs, var and layout, checks the seed
map against the original rng_master / seed_for draws, and re-hashes every frozen baseline file.
Writes reports/final_spec/item1_full_render_compat.{json,md} and item1_full_render_block_hashes.tsv.

PASS requires every check to be exact. On FAIL nothing is fixed. The report localizes the differing
context / target blocks.

Usage: python scripts/production/full_render_compat.py --phase render|compare [--run-dir D]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts" / "production"))
from validation_compat import BASE_PRED, BASE_REC, MAIN, REC, baseline_hashes  # noqa: E402

EXPECTED_SEMANTIC = "00cdb4f6bfd497c5ecc1e87c243a71ca9384dfe0fd196aba4d8a91fb4e5d054d"
CODE_COMMIT = "9d4ec68"
CHUNK = 6000
RAW_PB_MARK = "_pc300000_voteagree0.5.npy"
DEFAULT_RUN = ROOT / "data" / "interim" / "production_runs" / "item1_full_compat"
OUT = ROOT / "reports" / "final_spec"


def sha256_path(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def frozen_inputs() -> list[dict]:
    with open(BASE_REC / "inputs_sha256.csv") as f:
        return [r for r in csv.DictReader(f) if r["role"] == "input"]


def check_frozen() -> dict:
    rows = []
    for r in frozen_inputs():
        p = Path(r["path"])
        rows.append(dict(path=str(p), recorded=r["sha256"], now=sha256_path(p) if p.exists() else "MISSING"))
    for r in rows:
        r["equal"] = r["recorded"] == r["now"]
    return dict(n=len(rows), all_equal=all(r["equal"] for r in rows), files=rows)


def scan(path: Path) -> dict:
    """Semantic hash (identical byte stream to semantic_hash.py) + per (context, target) block hashes / totals."""
    import anndata as ad
    import scipy.sparse as sp
    a = ad.read_h5ad(path, backed="r")
    h = hashlib.sha256()
    var = [str(v) for v in a.var_names]
    h.update(("\n".join(var)).encode())
    tg = a.obs["target_gene"].astype(str).to_numpy()
    cx = a.obs["context"].astype(str).to_numpy()
    h.update(("\n".join(f"{t}\t{c}" for t, c in zip(tg, cx))).encode())
    obs_names = [str(v) for v in a.obs_names]
    meta = dict(shape=list(a.shape), obs_columns=list(a.obs.columns), var_columns=list(a.var.columns),
                obs_dtypes={c: str(a.obs[c].dtype.name) for c in a.obs.columns},
                obs_target_categories_sha256=hashlib.sha256("\n".join(map(str, a.obs["target_gene"].cat.categories)).encode()).hexdigest()
                if str(a.obs["target_gene"].dtype) == "category" else None,
                x_dtype=str(a.X.dtype), x_format=type(a.X).__name__,
                var_names_sha256=hashlib.sha256("\n".join(var).encode()).hexdigest(),
                obs_names_sha256=hashlib.sha256("\n".join(obs_names).encode()).hexdigest(),
                obs_layout_sha256=hashlib.sha256("\n".join(f"{t}\t{c}" for t, c in zip(tg, cx)).encode()).hexdigest(),
                obs_names_head=obs_names[:2], obs_names_context_breaks=[obs_names[i] for i in range(1, len(cx)) if cx[i] != cx[i - 1]])
    # contiguous (context, target) blocks
    blocks, s = [], 0
    for i in range(1, len(cx) + 1):
        if i == len(cx) or cx[i] != cx[s] or tg[i] != tg[s]:
            blocks.append((cx[s], tg[s], s, i))
            s = i
    n, g = a.shape
    bi = 0
    bh = {}
    nnz, max_cell, neg, nonint = 0, 0, 0, 0
    for s in range(0, n, CHUNK):
        e = min(n, s + CHUNK)
        X = sp.csr_matrix(a.X[s:e])
        X.sort_indices()
        d = X.data
        nonint += int(np.count_nonzero(d != np.round(d)))
        neg += int(np.count_nonzero(d < 0))
        di = d.astype(np.int64)
        lens = np.diff(X.indptr).astype(np.int64)
        idx = X.indices.astype(np.int32)
        h.update(lens.tobytes())
        h.update(idx.tobytes())
        h.update(di.tobytes())
        nnz += X.nnz
        if X.shape[0]:
            max_cell = max(max_cell, int(np.asarray(X.sum(axis=1)).max()))
        while bi < len(blocks) and blocks[bi][2] < e:
            c, t, b0, b1 = blocks[bi]
            if b0 < s or b1 > e:
                raise RuntimeError(f"block {c}/{t} rows {b0}-{b1} straddles chunk {s}-{e}; use a CHUNK multiple of the block size")
            r0, r1 = b0 - s, b1 - s
            p0, p1 = X.indptr[r0], X.indptr[r1]
            hb = hashlib.sha256()
            hb.update(lens[r0:r1].tobytes())
            hb.update(idx[p0:p1].tobytes())
            hb.update(di[p0:p1].tobytes())
            bh[(c, t, bi)] = dict(context=c, target=t, rows=b1 - b0, sha256=hb.hexdigest(), total=int(di[p0:p1].sum()),
                                 nnz=int(p1 - p0))
            bi += 1
    a.file.close()
    per = Counter(zip(cx, tg))
    meta.update(semantic_sha256=h.hexdigest(), n_cells=int(n), n_genes=int(g), contexts=dict(Counter(cx)),
                n_targets_per_context={c: len({t for (cc, t) in per if cc == c}) for c in sorted(set(cx))},
                cells_per_target_context_histogram={str(k): v for k, v in Counter(per.values()).items()},
                stored_entries=int(nnz), max_counts_per_cell=max_cell, negative_values=neg, non_integer_values=nonint)
    return dict(meta=meta, blocks=list(bh.values()))


def phase_render(args) -> int:
    from vcc2026.production.adapters import validation_abc_spec
    import run_pipeline as rp
    run_dir = args.run_dir
    if (run_dir / "seed_map.tsv").exists() or any(run_dir.glob("part_*.h5ad")):
        print(f"{run_dir} already holds render output; refusing to mix runs", flush=True)
        return 1
    run_dir.mkdir(parents=True, exist_ok=True)
    pre = check_frozen()
    (run_dir / "frozen_before.json").write_text(json.dumps(pre, indent=1))
    if not pre["all_equal"]:
        print("frozen baseline inputs differ from the record; not rendering", flush=True)
        return 1
    spec = validation_abc_spec(ROOT)
    spec_path = run_dir / "validation_spec.json"
    spec.save(spec_path)
    targets = list(spec.contexts[0].targets)
    assert all(list(cs.targets) == targets for cs in spec.contexts)
    rows_p = run_dir / "rows.json"
    rows_p.write_text(json.dumps(targets))
    bh = baseline_hashes()
    art = {}
    for c in spec.context_ids:
        cpm, pb = REC["cpm_render"][c], REC["pb_render"][c]
        assert RAW_PB_MARK not in cpm and RAW_PB_MARK not in pb
        art[c] = dict(d_cpm=str(MAIN / "data/interim" / cpm), d_cpm_rows=str(rows_p), d_cpm_sha256=bh[cpm],
                      d_pb=str(MAIN / "data/interim" / pb), d_pb_rows=str(rows_p), d_pb_sha256=bh[pb])
    (run_dir / "art.json").write_text(json.dumps(art, indent=1))
    git = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "diff", "--name-only", CODE_COMMIT, "--", "src", "scripts", "configs"], cwd=ROOT,
                           capture_output=True, text=True).stdout.split()
    (run_dir / "run_meta.json").write_text(json.dumps(dict(head=git, code_commit=CODE_COMMIT,
                                                           tracked_code_diff_vs_code_commit=dirty,
                                                           spec_sha256=spec.spec_sha256, started=time.strftime("%F %T")), indent=1))
    argv = [str(rp.PY_CE), str(ROOT / "scripts/production/render_contexts.py"), "--root", str(ROOT), "--spec", str(spec_path),
            "--config", str(ROOT / "configs/production.yaml"), "--artifacts", str(run_dir / "art.json"),
            "--run-dir", str(run_dir), "--fixed-m"]
    print(" ".join(argv), flush=True)
    t0 = time.time()
    rc = subprocess.run(argv, cwd=ROOT).returncode
    (run_dir / "render_rc.json").write_text(json.dumps(dict(rc=rc, seconds=round(time.time() - t0, 1),
                                                            finished=time.strftime("%F %T"))))
    print(f"render rc {rc} in {time.time() - t0:.0f}s", flush=True)
    return rc


EXPECTED_RUN_FILES = {"art.json", "rows.json", "run_meta.json", "frozen_before.json", "validation_spec.json",
                      "render_rc.json", "seed_map.tsv", "prediction.h5ad", "prediction.sha256", "spec_sha256.txt",
                      "precheck.json", "frozen_after.json"} | {f"part_{c}.{e}" for c in "ABC" for e in ("h5ad", "sha256", "metrics.json")}


def phase_precheck(args) -> int:
    """Integrity of the finished render before any comparison: exit status, no signal / OOM, complete and unique
    blocks, expected shape, no stray temporary or incomplete files."""
    import anndata as ad
    from vcc2026.production.spec import NormalizedSubmissionSpec
    run_dir = args.run_dir
    spec = NormalizedSubmissionSpec.load(run_dir / "validation_spec.json")
    canonical = 400
    res = {}
    rc = json.loads((run_dir / "render_rc.json").read_text())
    res["render_rc"] = rc
    log = Path(args.log).read_text() if args.log else ""
    unit = args.unit or ""
    jr = subprocess.run(["journalctl", "--user", "-u", unit, "--no-pager", "-o", "cat"], capture_output=True, text=True) \
        if unit else None
    jtxt = (jr.stdout + jr.stderr) if jr else ""
    alive = subprocess.run(["systemctl", "--user", "is-active", unit], capture_output=True, text=True).stdout.strip() if unit else "n/a"
    res["process"] = dict(exit_code=rc["rc"], killed_by_signal=rc["rc"] < 0, unit=unit, unit_state_now=alive,
                          oom_in_journal=("oom" in jtxt.lower()), journal_tail=jtxt.strip().splitlines()[-5:],
                          log_has_traceback="Traceback" in log, log_has_gate_failure="GATE FAILED" in log,
                          log_has_noncanonical_stop="NONCANONICAL" in log,
                          log_wrote_prediction=f"wrote {run_dir / 'prediction.h5ad'}" in log)
    files = sorted(x.name for x in run_dir.iterdir())
    res["run_dir_files"] = files
    res["unexpected_files"] = [f for f in files if f not in EXPECTED_RUN_FILES]
    res["tmp_or_incomplete_files"] = [f for f in files if any(k in f.lower() for k in (".tmp", "tmp_", "incomplete", ".part", "~"))]
    sha_ok = {}
    from vcc2026.production.spec import sha256_file
    for c in spec.context_ids:
        sha_ok[f"part_{c}"] = sha256_file(run_dir / f"part_{c}.h5ad") == (run_dir / f"part_{c}.sha256").read_text().strip()
    sha_ok["prediction"] = sha256_file(run_dir / "prediction.h5ad") == (run_dir / "prediction.sha256").read_text().strip()
    res["recorded_file_sha_match"] = sha_ok
    a = ad.read_h5ad(run_dir / "prediction.h5ad", backed="r")
    cx = a.obs["context"].astype(str).to_numpy()
    tg = a.obs["target_gene"].astype(str).to_numpy()
    shape = list(a.shape)
    a.file.close()
    runs, s0 = [], 0
    for i in range(1, len(cx) + 1):
        if i == len(cx) or cx[i] != cx[s0] or tg[i] != tg[s0]:
            runs.append((cx[s0], tg[s0], i - s0))
            s0 = i
    keys = [(c, t) for c, t, _ in runs]
    dup = [k for k, n in Counter(keys).items() if n > 1]
    per_ctx = Counter(c for c, _ in keys)
    expected = [(cs.context_id, t) for cs in spec.contexts for t in cs.targets]
    res["blocks"] = dict(n_blocks=len(runs), n_expected=len(expected), duplicate_blocks=[list(k) for k in dup],
                         missing_blocks=[list(k) for k in expected if k not in set(keys)],
                         block_order_equals_spec=keys == expected,
                         targets_per_context=dict(per_ctx),
                         cells_per_block_histogram={str(k): v for k, v in Counter(n for _, _, n in runs).items()},
                         n_cells=shape[0], n_genes=shape[1])
    b = res["blocks"]
    checks = dict(exit_code_0=rc["rc"] == 0, no_signal=rc["rc"] >= 0, no_oom=not res["process"]["oom_in_journal"],
                  renderer_finished=alive != "active",
                  log_clean=not (res["process"]["log_has_traceback"] or res["process"]["log_has_gate_failure"]
                                 or res["process"]["log_has_noncanonical_stop"]) and res["process"]["log_wrote_prediction"],
                  blocks_900=b["n_blocks"] == b["n_expected"] == 900,
                  targets_300_per_context=all(per_ctx[c] == 300 for c in spec.context_ids) and len(per_ctx) == 3,
                  cells_400_per_target=b["cells_per_block_histogram"] == {str(canonical): 900},
                  total_cells_360000=b["n_cells"] == 360000, genes_18533=b["n_genes"] == 18533,
                  no_missing_or_duplicate_blocks=not b["missing_blocks"] and not b["duplicate_blocks"],
                  block_order_equals_spec=b["block_order_equals_spec"],
                  no_tmp_incomplete_or_unexpected_files=not res["tmp_or_incomplete_files"] and not res["unexpected_files"],
                  recorded_file_shas_match=all(sha_ok.values()))
    res["checks"] = checks
    res["verdict"] = "PASS" if all(checks.values()) else "FAIL"
    (run_dir / "precheck.json").write_text(json.dumps(res, indent=1, default=str))
    print(f"precheck {res['verdict']}", flush=True)
    for k, v in checks.items():
        print(f"  {'ok  ' if v else 'FAIL'} {k}", flush=True)
    return 0 if res["verdict"] == "PASS" else 1


def phase_compare(args) -> int:
    import pandas as pd
    from vcc2026.production.spec import NormalizedSubmissionSpec
    from dual_moment_emitter import seed_for
    run_dir = args.run_dir
    pc = json.loads((run_dir / "precheck.json").read_text()) if (run_dir / "precheck.json").exists() else None
    if not pc or pc["verdict"] != "PASS":
        print("precheck missing or not PASS; no comparison", flush=True)
        return 1
    spec = NormalizedSubmissionSpec.load(run_dir / "validation_spec.json")
    res = dict(code_commit=CODE_COMMIT, precheck=pc["checks"], run_meta=json.loads((run_dir / "run_meta.json").read_text()),
               render=json.loads((run_dir / "render_rc.json").read_text()), expected_semantic_sha256=EXPECTED_SEMANTIC,
               inputs=dict(art=json.loads((run_dir / "art.json").read_text()), raw_pb_d_used=False))
    res["inputs"]["raw_pb_d_used"] = any(RAW_PB_MARK in v for a in res["inputs"]["art"].values() for v in a.values())
    new_path = run_dir / Path(spec.expected_output["path"]).name
    res["render"]["metrics"] = {c: json.loads((run_dir / f"part_{c}.metrics.json").read_text())["final"] for c in spec.context_ids}
    t0 = time.time()
    new = scan(new_path)
    base = scan(BASE_PRED)
    res["scan_seconds"] = round(time.time() - t0, 1)
    nm, bm = new["meta"], base["meta"]
    res["new"], res["baseline"] = nm, bm
    res["semantic"] = dict(new=nm["semantic_sha256"], baseline_rescan=bm["semantic_sha256"],
                           baseline_rescan_equals_expected=bm["semantic_sha256"] == EXPECTED_SEMANTIC,
                           new_equals_expected=nm["semantic_sha256"] == EXPECTED_SEMANTIC)
    # per (context, target) blocks
    nb, bb = new["blocks"], base["blocks"]
    rows = []
    for i in range(max(len(nb), len(bb))):
        x = nb[i] if i < len(nb) else {}
        y = bb[i] if i < len(bb) else {}
        rows.append(dict(block=i, context=x.get("context"), target=x.get("target"), base_context=y.get("context"),
                         base_target=y.get("target"), rows=x.get("rows"), base_rows=y.get("rows"),
                         sha256=x.get("sha256"), base_sha256=y.get("sha256"), total=x.get("total"), base_total=y.get("total"),
                         nnz=x.get("nnz"), base_nnz=y.get("nnz")))
    df = pd.DataFrame(rows)
    df["key_equal"] = (df.context == df.base_context) & (df.target == df.base_target) & (df.rows == df.base_rows)
    df["sha_equal"] = df.key_equal & (df.sha256 == df.base_sha256)
    df["total_equal"] = df.key_equal & (df.total == df.base_total)
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "item1_full_render_block_hashes.tsv", sep="\t", index=False)
    ctx_tot = {c: dict(new=int(df.loc[df.context == c, "total"].sum()), baseline=int(df.loc[df.base_context == c, "base_total"].sum()))
               for c in spec.context_ids}
    res["blocks"] = dict(n_new=len(nb), n_baseline=len(bb), n_expected=sum(len(cs.targets) for cs in spec.contexts),
                         key_equal=int(df.key_equal.sum()), sha_equal=int(df.sha_equal.sum()),
                         total_equal=int(df.total_equal.sum()),
                         per_context={c: dict(sha_equal=int(df.loc[df.context == c, "sha_equal"].sum()),
                                              n=int((df.context == c).sum()),
                                              first_differing=df.loc[(df.context == c) & ~df.sha_equal, "target"].head(10).tolist())
                                      for c in spec.context_ids},
                         per_context_total_counts=ctx_tot,
                         total_counts=dict(new=int(df.total.sum()), baseline=int(df.base_total.sum())))
    keys = ["shape", "obs_columns", "var_columns", "x_dtype", "x_format", "var_names_sha256", "obs_names_sha256",
            "obs_layout_sha256", "stored_entries", "max_counts_per_cell", "negative_values", "non_integer_values",
            "contexts", "n_targets_per_context", "cells_per_target_context_histogram"]
    res["layout"] = {k: dict(new=nm[k], baseline=bm[k], equal=nm[k] == bm[k]) for k in keys}
    res["layout_info_only"] = {k: dict(new=nm[k], baseline=bm[k]) for k in ("obs_dtypes", "obs_target_categories_sha256",
                                                                           "obs_names_head", "obs_names_context_breaks")}
    exp_t = [t for cs in spec.contexts for t in cs.targets for _ in range(cs.output_cells[t])]
    exp_c = [cs.context_id for cs in spec.contexts for t in cs.targets for _ in range(cs.output_cells[t])]
    res["layout_vs_spec"] = dict(obs_layout_sha256_spec=hashlib.sha256("\n".join(f"{t}\t{c}" for t, c in zip(exp_t, exp_c)).encode()).hexdigest())
    res["layout_vs_spec"]["equal_new"] = res["layout_vs_spec"]["obs_layout_sha256_spec"] == nm["obs_layout_sha256"]
    res["layout_vs_spec"]["equal_baseline"] = res["layout_vs_spec"]["obs_layout_sha256_spec"] == bm["obs_layout_sha256"]
    res["layout_vs_spec"]["n_cells_expected"] = len(exp_t)
    # seed map vs the original draws (independent of the production seed module)
    sm = pd.read_csv(run_dir / "seed_map.tsv", sep="\t", dtype=str)
    master = np.random.default_rng(111101)
    direct = {(cs.context_id, t): int(master.integers(0, 2**31 - 1)) for cs in spec.contexts for t in cs.targets}
    cell = sm[sm.stage == "render_cells"]
    ipf = sm[sm.stage == "ipf"]
    col = sm[sm.stage == "collapse"]
    col_ok = True
    for c in spec.context_ids:
        vals = col.loc[col.context == c, "value"].tolist()
        tg_c = col.loc[col.context == c, "target"].tolist()
        pos = [int(v.rsplit("#", 1)[1]) for v in vals]
        col_ok &= tg_c == list(spec.context(c).targets) and pos == list(range(pos[0], pos[0] + len(pos))) if pos else False
        col_ok &= all(v.startswith(f"default_rng(111101+1000+ord('{c}'))") for v in vals)
    res["seed_map"] = dict(rows=int(len(sm)), stages=dict(Counter(sm.stage)),
                           render_cells_n=int(len(cell)),
                           render_cells_equal_rng_master=bool(len(cell) == len(direct) and all(
                               int(v) == direct[(c, t)] for c, t, v in zip(cell.context, cell.target, cell.value))),
                           render_cells_order_equal_spec=list(zip(cell.context, cell.target)) == list(direct.keys()),
                           ipf_n=int(len(ipf)),
                           ipf_equal_seed_for=bool(len(ipf) == len(direct) and all(
                               int(v) == seed_for(f"{c}:{t}", 111101) for c, t, v in zip(ipf.context, ipf.target, ipf.value))),
                           collapse_one_call_per_target_in_order=bool(col_ok and len(col) == len(direct)),
                           seed_map_sha256=sha256_path(run_dir / "seed_map.tsv"))
    post = check_frozen()
    (run_dir / "frozen_after.json").write_text(json.dumps(post, indent=1))
    pre = json.loads((run_dir / "frozen_before.json").read_text())
    res["frozen_baseline"] = dict(n_files=post["n"], before_all_equal_record=pre["all_equal"], after_all_equal_record=post["all_equal"],
                                  changed=[r["path"] for r in post["files"] if not r["equal"]])
    # container bytes are recorded, not a criterion. Look the baseline up by full path: the Slot A prediction in the
    # record has the same file name.
    base_file_sha = {r["path"]: r["sha256"] for r in frozen_inputs()}[str(BASE_PRED)]
    res["new_prediction"] = dict(path=str(new_path), file_sha256=sha256_path(new_path), baseline_file_sha256=base_file_sha)
    res["new_prediction"]["file_bytes_identical_to_baseline"] = res["new_prediction"]["file_sha256"] == base_file_sha
    checks = dict(
        render_rc_0=res["render"]["rc"] == 0,
        raw_pb_d_not_used=not res["inputs"]["raw_pb_d_used"],
        baseline_rescan_reproduces_recorded_semantic=res["semantic"]["baseline_rescan_equals_expected"],
        semantic_sha_equal=res["semantic"]["new_equals_expected"],
        n_cells_360000=nm["n_cells"] == 360000, n_genes_18533=nm["n_genes"] == 18533,
        all_blocks_sha_equal=res["blocks"]["sha_equal"] == res["blocks"]["n_expected"] == res["blocks"]["n_new"] == res["blocks"]["n_baseline"],
        all_block_totals_equal=res["blocks"]["total_equal"] == res["blocks"]["n_expected"],
        per_context_totals_equal=all(v["new"] == v["baseline"] for v in ctx_tot.values()),
        overall_total_equal=res["blocks"]["total_counts"]["new"] == res["blocks"]["total_counts"]["baseline"],
        layout_all_equal=all(v["equal"] for v in res["layout"].values()),
        layout_equals_spec=res["layout_vs_spec"]["equal_new"],
        seed_map_render_cells=res["seed_map"]["render_cells_equal_rng_master"] and res["seed_map"]["render_cells_order_equal_spec"],
        seed_map_ipf=res["seed_map"]["ipf_equal_seed_for"],
        seed_map_collapse=res["seed_map"]["collapse_one_call_per_target_in_order"],
        frozen_baseline_unchanged=pre["all_equal"] and post["all_equal"],
        code_unchanged_vs_commit=not res["run_meta"]["tracked_code_diff_vs_code_commit"])
    res["checks"] = checks
    res["verdict"] = "PASS" if all(checks.values()) else "FAIL"
    res["item1_status"] = "fully_compatible_frozen" if res["verdict"] == "PASS" else "full_render_compat_failed"
    (OUT / "item1_full_render_compat.json").write_text(json.dumps(res, indent=1, default=str))
    write_md(res)
    print(f"verdict {res['verdict']}  semantic {nm['semantic_sha256']}", flush=True)
    for k, v in checks.items():
        print(f"  {'ok  ' if v else 'FAIL'} {k}", flush=True)
    return 0 if res["verdict"] == "PASS" else 1


def write_md(res: dict) -> None:
    b, s, sm = res["blocks"], res["semantic"], res["seed_map"]
    L = ["# Item 1 full-panel full-render compatibility vs toki315 (frozen downstream D)", "",
         f"verdict: **{res['verdict']}** -> item1_status: `{res['item1_status']}`", "",
         f"Code under test: commit {res['code_commit']} (HEAD {res['run_meta']['head']}; tracked src/scripts/configs diff vs "
         f"{res['code_commit']}: {res['run_meta']['tracked_code_diff_vs_code_commit'] or 'none'}). "
         f"Spec {res['run_meta']['spec_sha256']}; legacy_toki315_v0 seeds; fixed m = toki315's explicit m; "
         f"render rc {res['render']['rc']} in {res['render']['seconds']} s.", "",
         "Inputs: frozen CPM render D (A `_prom_nb50`, B/C `_prom`) and frozen downstream PB render D "
         "(`v11_D_pb_{A,B,C}_nb50`), all checked against the baseline record before the render. "
         f"Raw PB D (rebuilt 2026-10-03) used: {res['inputs']['raw_pb_d_used']}.", "",
         "## Semantic hash", "",
         f"- new prediction: `{s['new']}`",
         f"- expected (toki315): `{res['expected_semantic_sha256']}` -> equal: **{s['new_equals_expected']}**",
         f"- baseline re-scanned with this harness: `{s['baseline_rescan']}` (reproduces the recorded value: "
         f"{s['baseline_rescan_equals_expected']})",
         f"- file SHA-256 of the new prediction `{res['new_prediction']['file_sha256']}`, baseline file "
         f"`{res['new_prediction']['baseline_file_sha256']}`: byte-identical "
         f"{res['new_prediction']['file_bytes_identical_to_baseline']} (container bytes; recorded, not a criterion)", "",
         "## Context-target blocks", "",
         f"- blocks: new {b['n_new']}, baseline {b['n_baseline']}, expected {b['n_expected']}",
         f"- key (context, target, rows) equal: {b['key_equal']}; block SHA-256 equal: **{b['sha_equal']}**; "
         f"block count totals equal: {b['total_equal']}", ""]
    L += ["| context | blocks | sha equal | total counts new | total counts baseline | first differing |", "|---|---|---|---|---|---|"]
    for c, v in b["per_context"].items():
        t = b["per_context_total_counts"][c]
        L.append(f"| {c} | {v['n']} | {v['sha_equal']} | {t['new']} | {t['baseline']} | {', '.join(v['first_differing']) or '-'} |")
    L += ["", f"Overall total counts: new {b['total_counts']['new']}, baseline {b['total_counts']['baseline']}.",
          "", "Per-block table: `reports/final_spec/item1_full_render_block_hashes.tsv`.", "", "## obs / var / layout", "",
          "| field | new | baseline | equal |", "|---|---|---|---|"]
    for k, v in res["layout"].items():
        L.append(f"| {k} | `{v['new']}` | `{v['baseline']}` | {v['equal']} |")
    L += ["", f"Layout vs spec (target_gene, context per row): new {res['layout_vs_spec']['equal_new']}, "
              f"baseline {res['layout_vs_spec']['equal_baseline']}.", "",
          "Recorded only (container metadata, outside the semantic hash):", ""]
    for k, v in res["layout_info_only"].items():
        L.append(f"- {k}: new `{v['new']}` / baseline `{v['baseline']}`")
    L += ["", "## Seed map", "",
          f"- rows {sm['rows']} ({sm['stages']}); sha256 `{sm['seed_map_sha256']}`",
          f"- render_cells equal to the original `default_rng(111101)` draws, in spec order: "
          f"{sm['render_cells_equal_rng_master'] and sm['render_cells_order_equal_spec']}",
          f"- ipf equal to `seed_for(ctx:target, 111101)`: {sm['ipf_equal_seed_for']}",
          f"- collapse: one call per target on `default_rng(111101+1000+ord(ctx))`, in order: "
          f"{sm['collapse_one_call_per_target_in_order']}", "",
          "## Frozen baseline artifacts", "",
          f"- {res['frozen_baseline']['n_files']} files of the baseline record: equal before render "
          f"{res['frozen_baseline']['before_all_equal_record']}, after compare {res['frozen_baseline']['after_all_equal_record']}; "
          f"changed: {res['frozen_baseline']['changed'] or 'none'}", "", "## Checks", ""]
    for k, v in res["checks"].items():
        L.append(f"- {'PASS' if v else 'FAIL'} {k}")
    L += ["", "## Render metrics (fixed m, gates)", "", "| context | m | B | claim | B/claim | diff-cos median |", "|---|---|---|---|---|---|"]
    for c, m in res["render"]["metrics"].items():
        L.append(f"| {c} | {m['m']} | {m['B']:.6f} | {m['claim']:.6f} | {m['b_over_claim']:.4f} | {m['diffcos_median']:.4f} |")
    (OUT / "item1_full_render_compat.md").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase", choices=["render", "precheck", "compare"], required=True)
    ap.add_argument("--run-dir", type=Path, default=DEFAULT_RUN)
    ap.add_argument("--log", default=None, help="precheck: the render log")
    ap.add_argument("--unit", default=None, help="precheck: the systemd scope the render ran in")
    a = ap.parse_args()
    a.run_dir = a.run_dir.resolve()
    sys.exit({"render": phase_render, "precheck": phase_precheck, "compare": phase_compare}[a.phase](a))
