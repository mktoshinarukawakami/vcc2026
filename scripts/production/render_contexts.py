"""Production render stage, driven by a NormalizedSubmissionSpec.

Inputs: --spec (sealed NormalizedSubmissionSpec), --config (model config), --artifacts (JSON written by
run_pipeline.py: per context id, the D matrices chosen through cache keys + their row index files),
--run-dir. Contexts, each context's own ordered target list, output cells per context-target, the gene axis
and control files come ONLY from the spec; nothing is selected by context label or file-name suffix.

Order of checks per context (fail-stop, nothing rendered after a failure):
  1. every output_cells value == config canonical_output_cells, else NONCANONICAL_OUTPUT_CELL_COUNT
     (exit 3, requires_model_review: true) -- B/claim, collapse, emitter and variance formulas are NOT adapted
  2. control file sha256 == spec; control var_names == spec gene axis
  3. D rows found by target id for every target of the context (row order of the artifact is irrelevant)
Seeds come from the spec's seed policy (vcc2026.production.seeds); the seed handed out for every
(context, target, stage) is written to seed_map.tsv.

Amplitude m (vcc2026.production.m_policy), resolved before any heavy import:
  calibrate_b_claim (final adapters): per context, render at m_policy.calibration_m, write and verify
    calibration_<context>.json (control / D / spec hashes, seeds, params, B and claim, derived m), render at the
    derived m with the same seeds, accept only accepted_min <= B/claim <= accepted_max; result in
    calibration_<context>.result.json
  fixed_explicit_validation_only (validation adapter): the frozen explicit m, one render
  mock_initial_guess_first_n_only (--first-n only): render.m_initial_guess_for_mock_only; no prediction file
Any unresolved m STOPs with exit 5 (MPolicyStop); nothing is clamped and nothing falls back. Each part gets a
render key (part_<context>.render_key.json) that carries the calibration artifact SHA in calibrate mode.
Gates (exit 2): B/claim <= max, diff-space cosine median / low count, collapse keeps pb column sums, no
negative counts. --first-n N renders only the first N targets of each context (compatibility check; B/claim
and the cosine gates need the full panel and are skipped, the per-cell rows are written for comparison).
--fixed-m asserts the fixed explicit (validation) mode.

Usage: python render_contexts.py --root R --spec S --config C --artifacts A --run-dir D
                                 [--only-ctx ID] [--first-n N] [--fixed-m] [--concat]
"""
from __future__ import annotations

import argparse
import gc
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml


class GateFailure(RuntimeError):
    pass


class NoncanonicalStop(RuntimeError):
    pass


def check_canonical(ctx_spec, canonical: int) -> None:
    bad = {t: n for t, n in ctx_spec.output_cells.items() if n != canonical}
    if bad:
        ex = list(bad.items())[:5]
        raise NoncanonicalStop(f"NONCANONICAL_OUTPUT_CELL_COUNT context {ctx_spec.context_id}: {len(bad)} targets "
                               f"!= {canonical} (e.g. {ex}); requires_model_review: true; rendering not started")


def c_ctrl_proxy(ctrl_X, group_size: int, ts: float, ce_moments) -> float:
    """Median jackknife correction over control cells split into consecutive groups of `group_size`
    (the calibrated canonical output cell count)."""
    n_groups = ctrl_X.shape[0] // group_size
    codes = np.repeat(np.arange(n_groups), group_size)[:n_groups * group_size]
    C = ce_moments.jackknife_correction(ctrl_X[:n_groups * group_size], codes, n_groups, ts)
    valid = C[np.isfinite(C) & (C > 0)]
    return float(np.median(valid))


def select_rows(D_path: Path, rows_path: Path, targets: list[str]) -> np.ndarray:
    D = np.load(D_path)
    rows = json.loads(Path(rows_path).read_text())
    pos = {t: i for i, t in enumerate(rows)}
    missing = [t for t in targets if t not in pos]
    if missing:
        raise GateFailure(f"D artifact {Path(D_path).name} has no row for {missing[:5]}")
    return D[[pos[t] for t in targets]]


def render_one(cs, targets, m, cfg, root, mods, shared, policy, art, full_panel: bool):
    from vcc2026.production.spec import sha256_file
    rcfg = cfg["render"]
    genes, gene_pos, self_log2fc = shared["genes"], shared["gene_pos"], shared["self_log2fc"]
    ctx = cs.context_id
    ctrl_path = root / cs.control_file
    if sha256_file(ctrl_path) != cs.control_sha256:
        raise GateFailure(f"{ctx}: control file sha256 differs from the spec")
    ctrl = mods["ad"].read_h5ad(ctrl_path)
    if list(map(str, ctrl.var_names)) != genes:
        raise GateFailure(f"{ctx}: control var_names differ from the spec gene axis")
    ctrl_X = ctrl.X.tocsr()
    d_cpm = select_rows(Path(art["d_cpm"]), Path(art["d_cpm_rows"]), targets)
    D_pb = select_rows(Path(art["d_pb"]), Path(art["d_pb_rows"]), targets)
    ntc_sum = np.asarray(ctrl_X.sum(axis=0)).ravel().astype(np.float64)
    ntc_cpm = ntc_sum / max(ntc_sum.sum(), 1.0) * 1e6
    untested = ntc_cpm < rcfg["untested_cpm_below"]
    bulk_p_base = ntc_sum / ntc_sum.sum()
    pb_ratio = float(rcfg["pb_amplitude_abs"]) / float(rcfg["pb_reference_shrink"])
    cells = {t: cs.output_cells[t] for t in targets}

    t0 = time.time()
    ntc_dense = np.asarray(ctrl_X.todense(), dtype=np.int64)
    mean_p_base, bulk_p_render = mods["control_moments"](ntc_dense)
    cell_use = np.zeros(ntc_dense.shape[0], dtype=np.int64)
    pieces, pb_max, neg, start = [], 0.0, 0, 0
    bounds = {}
    for i, t in enumerate(targets):
        n = cells[t]
        counts, idx = mods["render_target"](ctx, ntc_dense, mean_p_base, bulk_p_render, len(genes), gene_pos.get(t),
                                            self_log2fc.get(t, 0.0), d_cpm[i], D_pb[i], n,
                                            policy.render_cell_seed(ctx, t), policy.ipf_seed(ctx, t),
                                            1.0, pb_ratio * m)
        cell_use[idx] += 1
        block = np.asarray(counts, dtype=np.int64)
        if block.shape[0] != n:
            raise GateFailure(f"{ctx}: target {t} has {block.shape[0]} cells, expected {n}")
        mask = untested.copy()
        gi = gene_pos.get(t)
        if gi is not None:
            mask[gi] = False
        new = mods["collapse_untested"](block, mask, rcfg["k_collapse"], policy.collapse_rng(ctx, t))
        pb_max = max(pb_max, float(np.abs(new.sum(axis=0) - block.sum(axis=0)).max()))
        neg += int((new < 0).sum())
        pieces.append(sp.csr_matrix(new.astype(np.int32)))
        bounds[t] = (start, start + n)
        start += n
    X2 = sp.vstack(pieces, format="csr")
    t_render = time.time() - t0
    del pieces, ntc_dense
    gc.collect()
    reuse = dict(n_ctrl=int(cell_use.size), total_draws=int(cell_use.sum()), cells_used_gt1x=int((cell_use > 1).sum()),
                 max_reuse=int(cell_use.max()))
    metrics = dict(m=m, n_targets=len(targets), collapse_pb_max_diff=pb_max, negative_counts=neg, reuse=str(reuse),
                   render_seconds=round(t_render, 1))
    if not full_panel:
        return X2, metrics
    cos = np.zeros(len(targets))
    for i, t in enumerate(targets):
        a, b = bounds[t]
        realized = np.asarray(X2[a:b].sum(axis=0)).ravel().astype(np.float64)
        realized /= max(realized.sum(), 1.0)
        gi = gene_pos.get(t)
        d_row = D_pb[i].copy()
        if gi is not None:
            d_row[gi] = self_log2fc.get(t, 0.0)
        d_pb = pb_ratio * m * d_row
        clip_pb = float(np.max(np.abs(d_pb))) + 1e-6 if np.any(d_pb != 0) else 1.0
        Bt = mods["desired_profile"](bulk_p_base, d_pb, clip=clip_pb)
        av, bvv = realized - bulk_p_base, Bt - bulk_p_base
        cos[i] = float(np.dot(av, bvv) / (np.linalg.norm(av) * np.linalg.norm(bvv) + 1e-30))
    ts = float(rcfg["budget_ts"])
    n_g = len(genes)
    codes = np.concatenate([np.full(cells[t], i) for i, t in enumerate(targets)])
    C_pred = mods["ce_moments"].jackknife_correction(X2, codes, len(targets), ts)
    mu = np.zeros((len(targets), n_g))
    for i, t in enumerate(targets):
        a, b = bounds[t]
        P = np.asarray(X2[a:b].sum(axis=0)).ravel().astype(np.float64)
        mu[i] = np.log1p(ts * P / max(P.sum(), 1.0))
    excl_col = np.array([gene_pos.get(t, -1) for t in targets], dtype=np.intp)
    wts = np.where(excl_col >= 0, 1.0 / (n_g - 1), 1.0 / n_g)
    B_m = float(mods["across_pert_budget"](mu, excl_col, wts))
    c_ctrl = c_ctrl_proxy(ctrl_X, int(cfg["canonical_output_cells"]), ts, mods["ce_moments"])
    claim_m = float((np.minimum(C_pred, c_ctrl) * wts).sum())
    metrics.update(B=B_m, claim=claim_m, c_ctrl=c_ctrl, b_over_claim=B_m / claim_m if claim_m > 0 else float("nan"),
                   diffcos_median=float(np.median(cos)), diffcos_p10=float(np.percentile(cos, 10)),
                   diffcos_min=float(cos.min()), diffcos_n_low=int((cos < cfg["gates"]["diffcos_low"]).sum()),
                   seconds=round(time.time() - t0, 1))
    return X2, metrics


def check_gates(ctx, met, gates):
    fails = []
    if not met["b_over_claim"] <= gates["b_over_claim_max"]:
        fails.append(f"B/claim {met['b_over_claim']:.4f} > {gates['b_over_claim_max']}")
    if not met["diffcos_median"] >= gates["diffcos_median_min"]:
        fails.append(f"diff-cos median {met['diffcos_median']:.4f} < {gates['diffcos_median_min']}")
    if met["diffcos_n_low"] > gates["diffcos_low_max"]:
        fails.append(f"{met['diffcos_n_low']} targets diff-cos < {gates['diffcos_low']} (max {gates['diffcos_low_max']})")
    if met["collapse_pb_max_diff"] != 0:
        fails.append(f"collapse changed pb column sums (max diff {met['collapse_pb_max_diff']})")
    if met["negative_counts"]:
        fails.append(f"{met['negative_counts']} negative counts")
    if fails:
        raise GateFailure(f"context {ctx}: " + "; ".join(fails))


def render_key(spec, cs, d_sha, mode, m, cal_sha, rcfg, root, first_n):
    from vcc2026.production.cache import config_sha, git_key, stage_code_sha
    return dict(stage="render", spec_sha256=spec.spec_sha256, context_id=cs.context_id,
                target_list_sha256=cs.target_list_sha256, gene_axis_sha256=spec.gene_axis["sha256"],
                control_sha256=cs.control_sha256, cpm_d_sha256=d_sha["cpm"], pb_d_sha256=d_sha["pb"],
                seed_policy=spec.profile["seed_policy"], global_seed=spec.profile["global_seed"],
                neighbor_policy=spec.profile.get("neighbor_policy"), m_mode=mode, m=m, calibration_artifact_sha256=cal_sha,
                render_config_sha256=config_sha(rcfg), git_sha=git_key(root),
                stage_code_sha256=stage_code_sha(root, "render"), first_n=first_n)


def part_is_complete(run_dir: Path, ctx: str, key: dict) -> bool:
    """Resume: the part exists, its SHA equals the recorded one and its render key equals the expected key."""
    from vcc2026.production.spec import sha256_file
    part, sha_p, key_p = (run_dir / f"part_{ctx}.h5ad", run_dir / f"part_{ctx}.sha256", run_dir / f"part_{ctx}.render_key.json")
    if not (part.exists() and sha_p.exists() and key_p.exists()):
        return False
    if json.loads(key_p.read_text())["key"] != key:
        return False
    return sha256_file(part) == sha_p.read_text().strip()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True, type=Path)
    ap.add_argument("--spec", required=True, type=Path)
    ap.add_argument("--config", required=True, type=Path)
    ap.add_argument("--artifacts", required=True, type=Path)
    ap.add_argument("--run-dir", required=True, type=Path)
    ap.add_argument("--only-ctx", default=None)
    ap.add_argument("--first-n", type=int, default=None)
    ap.add_argument("--fixed-m", action="store_true")
    ap.add_argument("--phase", choices=["all", "calibrate", "render"], default="all",
                    help="calibrate: calibration artifacts only; render: needs --resolved-spec in calibrate mode")
    ap.add_argument("--resolved-spec", type=Path, default=None)
    ap.add_argument("--concat", action="store_true", help="only concatenate existing parts")
    args = ap.parse_args()
    root = args.root.resolve()
    sys.path.insert(0, str(root / "scripts"))
    sys.path.insert(0, str(root / "src"))
    from vcc2026.production import m_policy as mpol
    from vcc2026.production import resolved_spec as rsp
    from vcc2026.production.spec import NormalizedSubmissionSpec, canonical_json, sha256_bytes, sha256_file
    from vcc2026.production.seeds import SeedRecorder, make_policy
    spec = NormalizedSubmissionSpec.load(args.spec)
    cfg = yaml.safe_load(args.config.read_text())
    art_all = json.loads(args.artifacts.read_text())
    run_dir = args.run_dir.resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    genes = spec.genes
    canonical = int(cfg["canonical_output_cells"])
    rcfg = cfg["render"]
    todo = [spec.context(args.only_ctx)] if args.only_ctx else list(spec.contexts)
    for cs in todo:          # cell-count check for every requested context BEFORE any heavy import or render
        check_canonical(cs, canonical)
    full = args.first_n is None
    mode = mpol.resolve_mode(spec, rcfg, full)          # m resolution, also before any heavy import
    if args.fixed_m and mode != mpol.FIXED_VALIDATION:
        raise mpol.MPolicyStop(f"STOP: --fixed-m given but the m mode is {mode}")
    mp = mpol.check_policy_config(rcfg) if mode == mpol.CALIBRATE else None
    if args.phase == "calibrate" and mode != mpol.CALIBRATE:
        raise mpol.MPolicyStop(f"STOP: --phase calibrate needs m mode {mpol.CALIBRATE} (have {mode})")
    d_sha = {cs.context_id: dict(cpm=sha256_file(Path(art_all[cs.context_id]["d_cpm"])),
                                 pb=sha256_file(Path(art_all[cs.context_id]["d_pb"])),
                                 cpm_rows=sha256_file(Path(art_all[cs.context_id]["d_cpm_rows"])),
                                 pb_rows=sha256_file(Path(art_all[cs.context_id]["d_pb_rows"]))) for cs in todo}
    # m per context, resolved BEFORE any heavy import; nothing is rendered if any context lacks a verified m
    m_ctx, cal_ctx = {}, {}
    if args.phase == "render" and mode == mpol.CALIBRATE:
        if args.resolved_spec is None:
            raise mpol.MPolicyStop("STOP: render in calibrate_b_claim mode needs --resolved-spec (m unresolved)")
        body, rsha = rsp.load_and_verify(args.resolved_spec, spec)
        for cs in todo:
            ctx = cs.context_id
            r = body["contexts"][ctx]
            m, sha, _ = mpol.load_and_verify(run_dir / r["calibration_artifact"], ctx, spec.spec_sha256, cs.control_sha256,
                                             d_sha[ctx]["cpm"], d_sha[ctx]["pb"], mp)
            if m != r["m"] or sha != r["calibration_artifact_sha256"]:
                raise mpol.MPolicyStop(f"STOP: {ctx}: resolved spec m/sha ({r['m']}, {r['calibration_artifact_sha256']}) "
                                       f"!= verified calibration artifact ({m}, {sha})")
            m_ctx[ctx], cal_ctx[ctx] = m, sha
        print(f"resolved spec {rsha}: m {m_ctx}", flush=True)
    elif mode == mpol.FIXED_VALIDATION:
        m_ctx = {cs.context_id: float(spec.profile["m_initial"][cs.context_id]) for cs in todo}
    elif mode == mpol.MOCK_GUESS:
        m_ctx = {cs.context_id: float(rcfg["m_initial_guess_for_mock_only"]) for cs in todo}
    if args.phase == "calibrate":        # resume: a present artifact must verify; it is never overwritten
        pending = []
        for cs in todo:
            cp = run_dir / f"calibration_{cs.context_id}.json"
            if cp.exists():
                mpol.load_and_verify(cp, cs.context_id, spec.spec_sha256, cs.control_sha256, d_sha[cs.context_id]["cpm"],
                                     d_sha[cs.context_id]["pb"], mp)
                print(f"[{cs.context_id}] calibration artifact present and verified; not recomputed", flush=True)
            else:
                pending.append(cs)
        todo = pending
    elif args.phase == "render" and full:
        pending = []
        for cs in todo:
            key = render_key(spec, cs, d_sha[cs.context_id], mode, m_ctx[cs.context_id], cal_ctx.get(cs.context_id), rcfg,
                             root, args.first_n)
            if part_is_complete(run_dir, cs.context_id, key):
                print(f"[{cs.context_id}] part complete and matches its render key; not re-rendered", flush=True)
            else:
                pending.append(cs)
        todo = pending

    if not args.concat and todo:
        import anndata as ad
        os.environ.setdefault("V11_TAG_IN", "unused-by-production-render")
        import build_vcc_submission_v4 as v4
        from build_v11_dualmoment_render import control_moments, render_target
        from collapse_test_contextA import collapse_untested
        from dual_moment_emitter import desired_profile
        from build_voteagree_punchnorm_and_norm13 import across_pert_budget
        try:
            import cell_eval2.moments as ce_moments
        except ImportError:
            ce_moments = None
        mods = dict(ad=ad, render_target=render_target, control_moments=control_moments, collapse_untested=collapse_untested,
                    desired_profile=desired_profile, across_pert_budget=across_pert_budget, ce_moments=ce_moments)
        union = []
        for cs in todo:
            for t in cs.targets[:args.first_n] if args.first_n else cs.targets:
                if t not in union:
                    union.append(t)
        self_log2fc, _d, _z = v4.compute_signals(genes, union)
        shared = dict(genes=genes, gene_pos={g: i for i, g in enumerate(genes)}, self_log2fc=self_log2fc)
        rec = SeedRecorder()
        policy = make_policy(spec, rec)
        for cs in todo:
            ctx = cs.context_id
            targets = list(cs.targets[:args.first_n]) if args.first_n else list(cs.targets)
            if full and ce_moments is None:
                raise GateFailure("cell_eval2 is required for the full-panel B/claim gates")
            art = art_all[ctx]
            history, cal_sha = [], cal_ctx.get(ctx)
            cal_seed_sha = None
            if mode == mpol.CALIBRATE and args.phase in ("all", "calibrate"):
                n0 = len(rec.table())
                m0 = float(mp["calibration_m"])
                print(f"[{ctx}] calibration render at m={m0:.4f} ({len(targets)} targets)", flush=True)
                X2, met = render_one(cs, targets, m0, cfg, root, mods, shared, policy, art, full)
                history.append(dict(met, phase="calibration"))
                print(f"[{ctx}] {json.dumps(history[-1])}", flush=True)
                del X2
                gc.collect()
                cal_seeds = rec.table()[n0:]
                cal_seed_sha = sha256_bytes(canonical_json(cal_seeds))
                ratio0, m_derived = mpol.derive_m(met["B"], met["claim"], mp)
                body = dict(context_id=ctx, spec_sha256=spec.spec_sha256, control_sha256=cs.control_sha256,
                            control_file=cs.control_file, cpm_d_sha256=d_sha[ctx]["cpm"], pb_d_sha256=d_sha[ctx]["pb"],
                            d_rows_sha256=dict(cpm=d_sha[ctx]["cpm_rows"], pb=d_sha[ctx]["pb_rows"]),
                            target_list_sha256=cs.target_list_sha256, n_targets=len(targets),
                            calibration_seed=dict(seed_policy=spec.profile["seed_policy"],
                                                  global_seed=spec.profile["global_seed"], n_seed_rows=len(cal_seeds),
                                                  seed_rows_sha256=cal_seed_sha),
                            params=dict({k: mp[k] for k in ("calibration_m", "target_ratio", "accepted_min",
                                                            "accepted_max", "m_cap")},
                                        budget_ts=rcfg["budget_ts"], canonical_output_cells=canonical,
                                        k_collapse=rcfg["k_collapse"], pool_k=rcfg["pool_k"],
                                        pb_amplitude_abs=rcfg["pb_amplitude_abs"],
                                        pb_reference_shrink=rcfg["pb_reference_shrink"],
                                        untested_cpm_below=rcfg["untested_cpm_below"]),
                            B_at_calibration_m=met["B"], claim_at_calibration_m=met["claim"],
                            ratio_at_calibration_m=ratio0, c_ctrl=met["c_ctrl"], derived_m=m_derived,
                            expected_b_over_claim=ratio0 * (m_derived / m0) ** 2,
                            calibration_render=dict(diffcos_median=met["diffcos_median"], diffcos_n_low=met["diffcos_n_low"],
                                                    collapse_pb_max_diff=met["collapse_pb_max_diff"],
                                                    negative_counts=met["negative_counts"], seconds=met["seconds"]))
                cal_path = run_dir / f"calibration_{ctx}.json"
                mpol.write_artifact(cal_path, body)
                # the final m comes ONLY from the artifact on disk, after every identity check
                m, cal_sha, _ = mpol.load_and_verify(cal_path, ctx, spec.spec_sha256, cs.control_sha256,
                                                     sha256_file(Path(art["d_cpm"])), sha256_file(Path(art["d_pb"])), mp)
                m_ctx[ctx] = m
                if args.phase == "calibrate":
                    print(f"[{ctx}] calibration artifact {cal_sha}: m {m:.6f}", flush=True)
                    continue
                policy = make_policy(spec, rec)          # same seeds for the final render
            elif mode == mpol.CALIBRATE:                 # phase render: seeds compared with the artifact's record
                cal_body = json.loads((run_dir / f"calibration_{ctx}.json").read_text())["body"]
                cal_seed_sha = cal_body["calibration_seed"]["seed_rows_sha256"]
            m = m_ctx[ctx]
            n1 = len(rec.table())
            print(f"[{ctx}] render at m={m:.4f} ({mode}; {len(targets)} targets)", flush=True)
            X2, met = render_one(cs, targets, m, cfg, root, mods, shared, policy, art, full)
            history.append(dict(met, phase="final"))
            print(f"[{ctx}] {json.dumps(history[-1])}", flush=True)
            final_seeds = rec.table()[n1:]
            pd.DataFrame(final_seeds).to_csv(run_dir / f"part_{ctx}.seed_map.tsv", sep="\t", index=False)
            if mode == mpol.CALIBRATE:
                same_seeds = sha256_bytes(canonical_json(final_seeds)) == cal_seed_sha
                result = dict(context_id=ctx, calibration_artifact_sha256=cal_sha, m=m, rendered_B=met["B"],
                              rendered_claim=met["claim"], rendered_b_over_claim=met["b_over_claim"],
                              accepted_min=mp["accepted_min"], accepted_max=mp["accepted_max"],
                              final_render_seeds_equal_calibration=same_seeds)
                (run_dir / f"calibration_{ctx}.result.json").write_text(json.dumps(result, indent=1, sort_keys=True))
                if not same_seeds:
                    raise mpol.MPolicyStop(f"STOP: {ctx}: final render seeds differ from the calibration render")
                mpol.check_rendered(met["b_over_claim"], mp)
            (run_dir / f"part_{ctx}.metrics.json").write_text(json.dumps(dict(final=met, history=history, m_mode=mode,
                                                                              calibration_artifact_sha256=cal_sha), indent=1))
            if full:
                check_gates(ctx, met, cfg["gates"])
            key = render_key(spec, cs, d_sha[ctx], mode, m, cal_sha, rcfg, root, args.first_n)
            mpol.check_render_key(key, mode, cal_sha)
            (run_dir / f"part_{ctx}.render_key.json").write_text(json.dumps(dict(key=key, render_key_sha256=sha256_bytes(
                canonical_json(key))), indent=1, sort_keys=True))
            obs = pd.DataFrame({"target_gene": [t for t in targets for _ in range(cs.output_cells[t])], "context": ctx},
                               index=[f"{ctx}_{j}" for j in range(X2.shape[0])])
            part = run_dir / f"part_{ctx}.h5ad"
            ad.AnnData(X=X2, obs=obs, var=pd.DataFrame(index=genes)).write_h5ad(part)
            (run_dir / f"part_{ctx}.sha256").write_text(sha256_file(part) + "\n")
            print(f"[{ctx}] wrote {part.name}", flush=True)
            del X2
            gc.collect()
        if args.phase == "calibrate":
            pd.DataFrame(rec.table()).to_csv(run_dir / "calibration_seed_map.tsv", sep="\t", index=False)
        elif not (args.phase == "render" and full):   # split full render: seed_map.tsv is built from the parts at concat
            pd.DataFrame(rec.table()).to_csv(run_dir / "seed_map.tsv", sep="\t", index=False)

    if args.phase == "calibrate":
        return
    parts = [run_dir / f"part_{c}.h5ad" for c in spec.context_ids]
    if all(p.exists() for p in parts) and args.first_n is None:
        out = run_dir / Path(spec.expected_output["path"]).name
        part_sha = {c: (run_dir / f"part_{c}.sha256").read_text().strip() for c in spec.context_ids}
        rec_p = run_dir / "prediction.concat.json"
        if out.exists() and rec_p.exists() and json.loads(rec_p.read_text()).get("parts_sha256") == part_sha:
            pred_sha = json.loads(rec_p.read_text())["prediction_sha256"]
            if sha256_file(out) != pred_sha:
                raise GateFailure(f"{out.name} differs from its concat record; not overwritten")
            print(f"{out.name} already concatenated from the current parts; not rewritten", flush=True)
            return
        import anndata as ad
        from anndata.experimental import concat_on_disk
        if out.exists():
            out.unlink()
        concat_on_disk([str(p) for p in parts], str(out), axis=0)
        chk = ad.read_h5ad(out, backed="r")
        n_exp = sum(sum(c.output_cells.values()) for c in spec.contexts)
        if chk.shape != (n_exp, len(genes)):
            raise GateFailure(f"concat shape {chk.shape} != {(n_exp, len(genes))}")
        chk.file.close()
        pred_sha = sha256_file(out)
        (run_dir / "prediction.sha256").write_text(pred_sha + "\n")
        (run_dir / "spec_sha256.txt").write_text(spec.spec_sha256 + "\n")
        seed_maps = [run_dir / f"part_{c}.seed_map.tsv" for c in spec.context_ids]
        if args.phase == "render" and all(p.exists() for p in seed_maps):
            pd.concat([pd.read_csv(p, sep="\t", dtype=str) for p in seed_maps]).to_csv(run_dir / "seed_map.tsv", sep="\t",
                                                                                       index=False)
        rec_p.write_text(json.dumps(dict(parts_sha256=part_sha, prediction_sha256=pred_sha), indent=1, sort_keys=True))
        print(f"wrote {out}", flush=True)


if __name__ == "__main__":
    try:
        main()
    except NoncanonicalStop as e:
        print(str(e), flush=True)
        raise SystemExit(3)
    except GateFailure as e:
        print(f"GATE FAILED: {e}", flush=True)
        raise SystemExit(2)
    except Exception as e:  # noqa: BLE001
        if type(e).__name__ == "MPolicyStop":
            print(f"M_POLICY {e}", flush=True)
            raise SystemExit(5)
        raise
