"""production-valcheck-v1 step 3-5: copy the mock D/E/F prediction, relabel the copy's contexts D->A, E->B, F->C, audit.

Only the copy is edited, and only two datasets of it: obs/context/categories ([D,E,F] -> [A,B,C], codes untouched, so
code 0/1/2 keeps meaning D/A, E/B, F/C) and obs/_index (prefix D_ -> A_, E_ -> B_, F_ -> C_, one to one, same order).
The audit compares every dataset and every attribute of the two files (everything else must be byte-identical),
re-scans the copy (values, blocks, totals) and maps its 900 block hashes onto the original's (A<-D, B<-E, C<-F).
counts-only semantic hash := sha256( var names joined by "\\n", then per 6000-row chunk: row nnz (int64), the stored
column indices (int32) and values (int64) ) -- the semantic hash without the target/context label lines.
Writes prediction_ABC.semantic.json and context_relabel_audit.json into the work dir; never touches the original.
"""
import datetime as dt
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path("/home/user/vcc_mock_rehearsal")
sys.path.insert(0, str(ROOT / "src"))
from vcc2026.production.output_validation import scan  # noqa: E402

ORIG = ROOT / "data/interim/production_runs/mock_def_full/prediction.h5ad"
WORK = ROOT / "data/interim/production_runs/validation_leaderboard/production_valcheck_v1"
DST = WORK / "prediction_ABC.h5ad"
EXP_SHA = "e5dbf21fc0c4f2df587f14d7d3d8b27821205d2e67bceb6d621599d2a3cdfe72"
EXP_SEM = "13d1a6ae88c2383952d3de452eea6e5ec519bf5ca347baa96cbf201ac25a793b"
MAP = {"D": "A", "E": "B", "F": "C"}
GENES = ROOT / "data/external/vcc_2026_controls/gene_names.csv"
PERTS = ROOT / "data/external/vcc_2026_controls/pert_counts.csv"
CHUNK = 6000
EDITED = {"obs/context/categories", "obs/_index"}


def now():
    return dt.datetime.now().astimezone().isoformat(timespec="seconds")


def sha_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def strs(ds):
    return [x.decode() if isinstance(x, bytes) else str(x) for x in ds[:]]


def dataset_hashes_and_counts_only(path):
    """sha256 of every dataset's values (+ dtype/shape) and the counts-only semantic hash, one pass."""
    out, attrs = {}, {}
    with h5py.File(path, "r") as f:
        def visit(name, obj):
            attrs[name] = {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in obj.attrs.items()}
            if isinstance(obj, h5py.Dataset) and not name.startswith("X/"):
                h = hashlib.sha256(f"{obj.dtype}|{obj.shape}".encode())
                if obj.dtype.kind == "O":
                    h.update("\n".join(strs(obj)).encode())
                else:
                    h.update(np.ascontiguousarray(obj[()]).tobytes())
                out[name] = h.hexdigest()
        attrs["/"] = {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in f.attrs.items()}
        f.visititems(visit)
        X = f["X"]
        indptr = X["indptr"][:]
        hd = hashlib.sha256(f"{X['data'].dtype}|{X['data'].shape}".encode())
        hi = hashlib.sha256(f"{X['indices'].dtype}|{X['indices'].shape}".encode())
        hp = hashlib.sha256(f"{X['indptr'].dtype}|{X['indptr'].shape}".encode())
        hp.update(indptr.tobytes())
        co = hashlib.sha256("\n".join(strs(f["var/_index"])).encode())
        n = len(indptr) - 1
        for s in range(0, n, CHUNK):
            e = min(n, s + CHUNK)
            p0, p1 = int(indptr[s]), int(indptr[e])
            idx = X["indices"][p0:p1]
            dat = X["data"][p0:p1]
            hd.update(dat.tobytes())
            hi.update(idx.tobytes())
            co.update(np.diff(indptr[s:e + 1]).astype(np.int64).tobytes())
            co.update(idx.astype(np.int32).tobytes())
            co.update(dat.astype(np.int64).tobytes())
        out["X/data"], out["X/indices"], out["X/indptr"] = hd.hexdigest(), hi.hexdigest(), hp.hexdigest()
    return out, attrs, co.hexdigest()


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    rec = dict(started=now(), original=str(ORIG), copy=str(DST), mapping=MAP)
    st0 = ORIG.stat()
    rec["original_before"] = dict(sha256=sha_file(ORIG), mtime_ns=st0.st_mtime_ns, bytes=st0.st_size, inode=st0.st_ino,
                                  nlink=st0.st_nlink)
    assert rec["original_before"]["sha256"] == EXP_SHA, "original prediction SHA differs; stop"
    assert not DST.exists(), f"{DST} exists; never overwritten"
    # ---- 3. copy (reflink if the filesystem supports it, else a normal copy; never a hard link)
    r = subprocess.run(["cp", "--reflink=auto", str(ORIG), str(DST)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    sd = DST.stat()
    rec["copy"] = dict(method="cp --reflink=auto", sha256_after_copy=sha_file(DST), inode=sd.st_ino, nlink=sd.st_nlink,
                       is_symlink=DST.is_symlink(), same_inode_as_original=sd.st_ino == st0.st_ino)
    assert rec["copy"]["sha256_after_copy"] == EXP_SHA and not rec["copy"]["same_inode_as_original"] \
        and sd.st_nlink == 1 and not DST.is_symlink()
    # ---- 4. relabel the copy: context categories and obs index only
    with h5py.File(DST, "r+") as f:
        cat = f["obs/context/categories"]
        old_cat = strs(cat)
        assert old_cat == ["D", "E", "F"], old_cat
        codes = f["obs/context/codes"][:]
        assert set(np.unique(codes).tolist()) == {0, 1, 2}
        cat[...] = np.array([MAP[c] for c in old_cat], dtype=object)
        idx = f["obs/_index"]
        old_idx = strs(idx)
        pre = np.array([s.split("_", 1)[0] for s in old_idx])
        assert (pre == np.array(old_cat)[codes]).all(), "obs index prefix does not match the context code"
        new_idx = [MAP[s[0]] + s[1:] for s in old_idx]
        idx[...] = np.array(new_idx, dtype=object)
    rec["relabel"] = dict(at=now(), categories=dict(old=old_cat, new=[MAP[c] for c in old_cat]),
                          code_meaning={"0": "D->A", "1": "E->B", "2": "F->C"},
                          code_counts={str(k): int(v) for k, v in zip(*np.unique(codes, return_counts=True))},
                          obs_index_example=dict(old=[old_idx[0], old_idx[-1]], new=[new_idx[0], new_idx[-1]]))
    # ---- 5. audit
    ho, ao, co_o = dataset_hashes_and_counts_only(ORIG)
    hc, ac, co_c = dataset_hashes_and_counts_only(DST)
    differ = sorted(k for k in set(ho) | set(hc) if ho.get(k) != hc.get(k))
    attr_differ = sorted(k for k in set(ao) | set(ac) if ao.get(k) != ac.get(k))
    with h5py.File(DST, "r") as f:
        new_cat = strs(f["obs/context/categories"])
        new_idx_rb = strs(f["obs/_index"])
        codes_c = f["obs/context/codes"][:]
    sc = scan(DST)
    ov = json.loads((ORIG.parent / "output_validation.json").read_text())
    old_blocks = [l.split("\t") for l in (ORIG.parent / "block_hashes.tsv").read_text().splitlines()]
    hdr, old_blocks = old_blocks[0], old_blocks[1:]
    ci, ti, hi_ = hdr.index("context"), hdr.index("target"), hdr.index("sha256")
    old_map = {(b[ci], b[ti]): b[hi_] for b in old_blocks}
    old_order = [(b[ci], b[ti]) for b in old_blocks]
    new_order = [(b["context"], b["target"]) for b in sc["blocks"]]
    inv = {v: k for k, v in MAP.items()}
    block_match = [old_map.get((inv[b["context"]], b["target"])) == b["sha256"] for b in sc["blocks"]]
    genes = [l.strip() for l in GENES.read_text().splitlines() if l.strip()]
    if genes and genes[0] in ("gene_name", "gene", "genes"):
        genes = genes[1:]
    cx, tg = np.asarray(sc["contexts"]), np.asarray(sc["targets"])
    per_ctx = {c: int((cx == c).sum()) for c in ("A", "B", "C", "D", "E", "F")}
    tot_ctx = {}
    for b in sc["blocks"]:
        tot_ctx[b["context"]] = tot_ctx.get(b["context"], 0) + b["total"]
    targets_per_ctx = {c: len({b["target"] for b in sc["blocks"] if b["context"] == c}) for c in "ABC"}
    rows_ok = all(b["rows"] == 400 for b in sc["blocks"])
    sem = dict(copy_semantic_sha256_with_labels=sc["semantic_sha256"], original_semantic_sha256=ov["semantic_sha256"],
               counts_only_semantic_sha256=dict(original=co_o, copy=co_c),
               counts_only_definition="sha256(var names '\\n'-joined, then per 6000-row chunk: row nnz int64, stored "
                                      "indices int32, values int64); no target/context label lines",
               block_hashes_definition="output_validation.scan per (context,target) block: row nnz, sorted indices, "
                                       "int64 values; labels not included", at=now())
    (WORK / "prediction_ABC.semantic.json").write_text(json.dumps(sem, indent=1))
    st1 = ORIG.stat()
    orig_after = dict(sha256=sha_file(ORIG), mtime_ns=st1.st_mtime_ns, bytes=st1.st_size)
    checks = dict(
        shape_360000x18533=sc["shape"] == [360000, 18533],
        contexts_ABC_only=set(cx.tolist()) == {"A", "B", "C"},
        cells_A_B_C_120000=per_ctx["A"] == per_ctx["B"] == per_ctx["C"] == 120000,
        cells_D_E_F_0=per_ctx["D"] == per_ctx["E"] == per_ctx["F"] == 0,
        targets_300_per_context=all(v == 300 for v in targets_per_ctx.values()),
        cells_400_per_context_target=rows_ok and len(sc["blocks"]) == 900,
        total_cells_360000=len(cx) == 360000,
        official_gene_order=sc["var_names"] == genes and len(genes) == 18533,
        only_context_metadata_changed=differ == sorted(EDITED),
        attributes_unchanged=not attr_differ,
        categories_mapped_positionally=new_cat == ["A", "B", "C"],
        codes_unchanged=bool((codes_c == codes).all()),
        obs_index_one_to_one=new_idx_rb == new_idx and len(set(new_idx_rb)) == 360000,
        target_labels_and_order_unchanged=ho.get("obs/target_gene/codes") == hc.get("obs/target_gene/codes")
        and ho.get("obs/target_gene/categories") == hc.get("obs/target_gene/categories"),
        cell_order_unchanged=ho.get("obs/context/codes") == hc.get("obs/context/codes"),
        var_unchanged=ho.get("var/_index") == hc.get("var/_index"),
        sparse_structure_unchanged=ho["X/indptr"] == hc["X/indptr"] and ho["X/indices"] == hc["X/indices"],
        raw_counts_unchanged=ho["X/data"] == hc["X/data"],
        stored_entries_unchanged=sc["stored_entries"] == ov["stored_entries"],
        total_umi_unchanged=sum(tot_ctx.values()) == ov["total_counts"]
        and all(tot_ctx[MAP[c]] == v for c, v in ov["total_counts_per_context"].items()),
        max_counts_per_cell_unchanged=sc["max_counts_per_cell"] == ov["max_counts_per_cell"],
        no_nan_inf=sc["nan_values"] == 0 and sc["inf_values"] == 0,
        nonnegative_integer=sc["negative_values"] == 0 and sc["non_integer_values"] == 0 and "int" in sc["x_dtype"],
        no_control_cells="non-targeting" not in set(tg.tolist()),
        block_order_mapped=[(inv[c], t) for c, t in new_order] == old_order,
        blocks_900_of_900_match=len(block_match) == 900 and all(block_match),
        counts_only_semantic_equal=co_o == co_c,
        original_semantic_recorded=ov["semantic_sha256"] == EXP_SEM,
        original_sha_unchanged=orig_after["sha256"] == EXP_SHA == rec["original_before"]["sha256"],
        original_mtime_unchanged=orig_after["mtime_ns"] == rec["original_before"]["mtime_ns"])
    rec.update(dataset_hash_differences=differ, attribute_differences=attr_differ, per_context_cells=per_ctx,
               targets_per_context=targets_per_ctx, totals_per_context=tot_ctx,
               original_totals_per_context=ov["total_counts_per_context"], stored_entries=sc["stored_entries"],
               max_counts_per_cell=sc["max_counts_per_cell"], blocks_matched=sum(block_match), x_dtype=sc["x_dtype"],
               copy_sha256_after_relabel=sha_file(DST), original_after=orig_after, semantic=sem,
               bundle=dict(gene_names_csv=sha_file(GENES), pert_counts_csv=sha_file(PERTS)), checks=checks,
               verdict="PASS" if all(checks.values()) else "FAIL", finished=now())
    (WORK / "context_relabel_audit.json").write_text(json.dumps(rec, indent=1, default=str))
    print(rec["verdict"], [k for k, v in checks.items() if not v])
    return 0 if rec["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
