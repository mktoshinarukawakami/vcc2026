"""Diagnose why v4-k015's real de_wilcoxon_lfc_nmae (raw) rose to 1.398 despite
kappa-scaled shrinkage of the downstream delta (which should pull lfc_pred
toward 0, and at lfc_pred=0 nmae=1.0 exactly -- see cell_eval2/metrics/de.py
de_lfc_nmae docstring). 1.398 > 1.0 means there IS a real error source beyond
"not enough signal": something is pushing pred_lfc in the WRONG direction or
adding noise unrelated to the injected delta.

cell_eval2's own real-bundle path uses control_source="real": a predicted
perturbation's lfc is computed against the REAL control's own cells, not the
prediction's own (resampled) control cells. We replicate that here using the
CPM recipe from docs/de_recipe.md / CLAUDE.md:
  1. per-cell total -> 1e6 (CPM)
  2. group-wise arithmetic mean of CPM
  3. log2((pred_mean_cpm + 1e-9) / (real_ctrl_mean_cpm + 1e-9))

Three candidate root causes to adjudicate, per user instruction:
  (a) log-normal jitter + Poisson resample = double noise source
      -- N/A check: v4 has NO blanket jitter (design point 4), so this
      predicts v4 should show LESS spurious variance than v1 (which has both).
  (b) total NOT restored after applying delta -> compositional drift
      -- v4's build_prediction() DOES restore total (restore_factor). But the
      restoration itself is a uniform multiplicative rescale applied to EVERY
      gene in the cell (including genes with delta=0), which converts a
      sparse edit (self KD + shrunk downstream) into a global shift. Test via
      kappa=0: at kappa=0 the only intentional edit left is self_log2fc on
      the target gene, so downstream genes' pred_lfc should be ~0 UNLESS the
      restore-total step itself smears the target's mass loss across all
      other genes.
  (c) all-400-cells-zero for some gene -> pred_mean_cpm=0 -> lfc runs to
      log2(1e-9/ctrl) ~ -30, a numerical runaway that can dominate the NMAE
      numerator on any gene that lands in the real-significant gate.
"""

from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

CONTROLS_DIR = REPO_ROOT / "data" / "external" / "vcc_2026_controls"
SCRATCH = Path("/tmp/claude-1000/-home-azureuser-vcc/a06f543b-1301-42ad-b338-16fedfb14af2/scratchpad/nmae_diag")
REPORT_PATH = REPO_ROOT / "reports" / "nmae_diagnosis.md"
CELLS_PER_PERT = 400
LFC_FLAG_THRESHOLD = 5.0
N_SUBSAMPLE_PERTS = 40  # for the kappa=0 renderer-noise check (full 300 not needed for a variance check)

# ---- v1 reconstruction parameters (from build_vcc_submission_v3.py's documented
# "v1-base": real control resample + log-normal jitter sigma=0.15, seed=43, NO
# target-gene modification at all -- the original data/interim/vcc_submission/
# prediction.h5ad was deleted after submission and not recoverable; this is a
# faithful re-derivation from the recipe recorded in v2/v3's script docstrings,
# not the literal original bytes. Flagged explicitly, not silently assumed.)
V1_JITTER_SIGMA = 0.15
V1_SEED = 43


def real_control_cpm_mean(ctx: str) -> tuple[np.ndarray, list[str], np.ndarray]:
    a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
    genes = list(a.var_names)
    X = a.X.toarray().astype(np.float64)
    total = X.sum(axis=1, keepdims=True)
    cpm = X / np.maximum(total, 1.0) * 1e6
    return cpm.mean(axis=0), genes, total.ravel()


def group_cpm_mean(counts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    total = counts.sum(axis=1)
    cpm = counts / np.maximum(total, 1.0)[:, None] * 1e6
    return cpm.mean(axis=0), total


GATE_CPM_MIN = 5.0  # confirmed in cell_eval2/config.py: filter_gene_min_cpm_cell=5.0 (v2/vcc2026
# default) -- the REAL significance gate (what de_lfc_nmae actually sums over) only ever
# includes genes whose REAL CONTROL mean CPM clears this. Genes below it (e.g. our earlier
# CPM~0.05-0.12 "top offenders") can never enter the NMAE gate regardless of how badly our
# prediction mishandles them -- they inflate MSE (ungated) but are NMAE-irrelevant noise.


def analyze_groups(name: str, group_iter, ctrl_cpm: dict[str, np.ndarray]):
    """group_iter yields (pert, ctx, counts: (n_cells, n_genes) raw count array)."""
    rows = []
    lib_sizes_pred = []
    n_allzero_total = 0
    n_groups = 0
    gate_allzero_lfc = []  # pred_lfc for CPM>=5-gate-eligible genes that landed all-zero
    for pert, ctx, counts in group_iter:
        n_groups += 1
        pred_cpm, totals = group_cpm_mean(counts)
        lib_sizes_pred.append(totals)
        lfc = np.log2((pred_cpm + 1e-9) / (ctrl_cpm[ctx] + 1e-9))
        flagged = np.abs(lfc) > LFC_FLAG_THRESHOLD
        n_flag = int(flagged.sum())
        allzero = (counts == 0).all(axis=0)
        n_allzero = int(allzero.sum())
        n_allzero_total += n_allzero
        gate_eligible = ctrl_cpm[ctx] >= GATE_CPM_MIN
        gate_allzero = gate_eligible & allzero
        n_gate_allzero = int(gate_allzero.sum())
        if n_gate_allzero:
            gate_allzero_lfc.extend(lfc[gate_allzero].tolist())
        rows.append({
            "pert": pert, "context": ctx,
            "n_genes_lfc_gt5": n_flag,
            "mean_pred_cpm_flagged": float(pred_cpm[flagged].mean()) if n_flag else 0.0,
            "mean_ctrl_cpm_flagged": float(ctrl_cpm[ctx][flagged].mean()) if n_flag else 0.0,
            "n_genes_allzero": n_allzero,
            "n_gate_eligible": int(gate_eligible.sum()),
            "n_gate_allzero": n_gate_allzero,
        })
    df = pd.DataFrame(rows)
    lib = np.concatenate(lib_sizes_pred) if lib_sizes_pred else np.array([])
    return df, lib, n_allzero_total, n_groups, np.array(gate_allzero_lfc)


def load_v4k015():
    """Rows are laid out in contiguous blocks (verified: each block is exactly
    CELLS_PER_PERT rows of one (context, target_gene) pair), but block order is
    NOT alphabetical category order -- it follows the original build loop's
    pert_counts.csv order. Detect block boundaries directly from obs instead of
    assuming an order, so we can slice by block index (cheap) rather than
    boolean-masking the full 360,000-row matrix 900 times."""
    a = ad.read_h5ad(SCRATCH / "pred_v4k015.h5ad", backed="r")
    genes = list(a.var_names)
    obs = a.obs
    ctx_arr = obs["context"].to_numpy()
    pert_arr = obs["target_gene"].to_numpy()
    n = len(obs)
    assert n % CELLS_PER_PERT == 0
    n_blocks = n // CELLS_PER_PERT
    X = a.X  # backed sparse, sliced lazily per block below

    starts = np.arange(0, n, CELLS_PER_PERT)
    for s in starts:
        e = s + CELLS_PER_PERT
        assert (ctx_arr[s] == ctx_arr[e - 1]) and (pert_arr[s] == pert_arr[e - 1]), (
            f"block at row {s} is not a uniform (context, target_gene) run of {CELLS_PER_PERT} -- "
            "layout assumption violated, do not silently proceed"
        )
    perts = list(dict.fromkeys(pert_arr[starts]))
    contexts = list(dict.fromkeys(ctx_arr[starts]))
    assert n_blocks == len(perts) * len(contexts) or n_blocks == 300 * 3

    def gen():
        for s in starts:
            e = s + CELLS_PER_PERT
            counts = np.asarray(X[s:e].todense(), dtype=np.float64)
            yield pert_arr[s], ctx_arr[s], counts

    return genes, perts, contexts, gen()


def build_v1_equivalent(genes: list[str], perts: list[str], contexts: list[str]):
    rng = np.random.default_rng(V1_SEED)

    def gen():
        for ctx in contexts:
            a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
            assert list(a.var_names) == genes
            ctrl_X = a.X.tocsr()
            n_ctrl = ctrl_X.shape[0]
            for pert in perts:
                idx = rng.integers(0, n_ctrl, size=CELLS_PER_PERT)
                base = ctrl_X[idx].toarray().astype(np.float64)
                factors = rng.lognormal(mean=0.0, sigma=V1_JITTER_SIGMA, size=CELLS_PER_PERT)
                jittered = base * factors[:, None]
                noisy = rng.poisson(jittered).astype(np.float64)
                yield pert, ctx, noisy

    return gen()


def build_v4_kappa0(genes: list[str], perts: list[str], contexts: list[str]):
    import build_vcc_submission_v4 as v4
    self_log2fc, delta, z = v4.compute_signals(genes, perts)
    rng_master = np.random.default_rng(9001)
    gene_pos = {g: i for i, g in enumerate(genes)}

    def gen():
        for ctx in contexts:
            a = ad.read_h5ad(CONTROLS_DIR / f"context_{ctx}.h5ad")
            assert list(a.var_names) == genes
            ctrl_X = a.X.tocsr()
            n_ctrl = ctrl_X.shape[0]
            for pert in perts:
                seed = rng_master.integers(0, 2**31 - 1)
                rng = np.random.default_rng(seed)
                idx = rng.integers(0, n_ctrl, size=CELLS_PER_PERT)
                base = ctrl_X[idx].toarray().astype(np.float64)
                original_total = base.sum(axis=1)
                modified = base.copy()
                gi = gene_pos.get(pert)
                if gi is not None:
                    per_cell_log2fc = self_log2fc[pert] + rng.normal(0.0, v4.SELF_PER_CELL_SD, size=CELLS_PER_PERT)
                    per_cell_log2fc = np.clip(per_cell_log2fc, *v4.SELF_LOG2FC_CLIP)
                    modified[:, gi] *= 2.0 ** per_cell_log2fc
                # kappa = 0 -> downstream_log2fc is identically zero, skip that multiply
                new_total = modified.sum(axis=1)
                with np.errstate(divide="ignore", invalid="ignore"):
                    restore_factor = np.where(new_total > 0, original_total / new_total, 1.0)
                modified *= restore_factor[:, None]
                noisy = rng.poisson(modified).astype(np.float64)
                yield pert, ctx, noisy

    return gen()


def fmt_table(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, row in df.iterrows():
        vals = []
        for c in cols:
            v = row[c]
            vals.append(f"{v:.4f}" if isinstance(v, float) else str(v))
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines)


def main() -> None:
    genes_ctrl = pd.read_csv(CONTROLS_DIR / "gene_names.csv")["gene_name"].tolist()
    all_perts = pd.read_csv(CONTROLS_DIR / "pert_counts.csv")["target_gene"].tolist()
    contexts = ["A", "B", "C"]

    print("loading real control CPM means per context...")
    ctrl_cpm = {}
    ctrl_lib = {}
    for ctx in contexts:
        m, genes_c, lib = real_control_cpm_mean(ctx)
        assert genes_c == genes_ctrl
        ctrl_cpm[ctx] = m
        ctrl_lib[ctx] = lib
    ctrl_lib_all = np.concatenate([ctrl_lib[c] for c in contexts])

    print("loading v4-k015 prediction (extracted h5ad)...")
    genes_v4, perts_v4, ctx_v4, gen_v4 = load_v4k015()
    assert genes_v4 == genes_ctrl
    print(f"v4-k015: {len(perts_v4)} perts x {len(ctx_v4)} contexts")

    df_v4, lib_v4, allzero_v4, ngroups_v4, gate0_v4 = analyze_groups("v4-k015", gen_v4, ctrl_cpm)

    print("building v1-equivalent reconstruction (full 300 perts)...")
    df_v1, lib_v1, allzero_v1, ngroups_v1, gate0_v1 = analyze_groups(
        "v1-recon", build_v1_equivalent(genes_ctrl, all_perts, contexts), ctrl_cpm
    )

    print(f"building v4 kappa=0 renderer check on {N_SUBSAMPLE_PERTS} sampled perts...")
    rng = np.random.default_rng(777)
    sub_perts = list(rng.choice(perts_v4, size=N_SUBSAMPLE_PERTS, replace=False))
    # materialize (small: 40 perts x 3 ctx x 400 cells) since we need two passes
    # over this one -- the aggregate table, and the target/non-target lfc split.
    groups_k0 = list(build_v4_kappa0(genes_ctrl, sub_perts, contexts))
    df_k0, lib_k0, allzero_k0, ngroups_k0, gate0_k0 = analyze_groups(
        "v4-kappa0", ((p, c, x) for p, c, x in groups_k0), ctrl_cpm
    )

    # pred_lfc distribution at kappa=0, restricted to NON-target genes only (the
    # ones that should be untouched if the restore-total step were gene-local),
    # split further into gate-eligible (real control CPM>=5, i.e. the genes that
    # can actually appear in de_lfc_nmae's gate) vs sub-threshold genes.
    non_target_lfc = []
    non_target_lfc_gate = []
    target_lfc = []
    gene_pos = {g: i for i, g in enumerate(genes_ctrl)}
    for pert, ctx, counts in groups_k0:
        pred_cpm, _ = group_cpm_mean(counts)
        lfc = np.log2((pred_cpm + 1e-9) / (ctrl_cpm[ctx] + 1e-9))
        gi = gene_pos.get(pert)
        if gi is not None:
            target_lfc.append(lfc[gi])
            mask = np.ones(len(genes_ctrl), dtype=bool)
            mask[gi] = False
            non_target_lfc.append(lfc[mask])
            gate_mask = mask & (ctrl_cpm[ctx] >= GATE_CPM_MIN)
            non_target_lfc_gate.append(lfc[gate_mask])
    non_target_lfc = np.concatenate(non_target_lfc)
    non_target_lfc_gate = np.concatenate(non_target_lfc_gate)
    target_lfc = np.array(target_lfc)

    def q(arr, ps=(0, 1, 5, 25, 50, 75, 95, 99, 100)):
        return {f"p{p}": float(np.percentile(arr, p)) for p in ps}

    def hist_text(arr, bins):
        counts, edges = np.histogram(arr, bins=bins)
        lines = []
        for i in range(len(counts)):
            lines.append(f"  [{edges[i]:.0f}, {edges[i+1]:.0f}): {counts[i]}")
        return "\n".join(lines)

    lib_bins = [0, 2000, 5000, 8000, 12000, 16000, 20000, 30000, 50000, 100000, 1_000_000]

    report = []
    report.append("# NMAE 崩壊診断 (v4-k015)\n")
    report.append(f"- 提出物: `data/interim/vcc_submission_v4_k015/prediction_v4_k015.vcc` (展開先: {SCRATCH}/pred_v4k015.h5ad)")
    report.append("- v1 は元ファイルが削除済みのため、v2/v3 スクリプトのdocstringに記録された")
    report.append(f"  レシピ (real control resample + log-normal jitter sigma={V1_JITTER_SIGMA}, seed={V1_SEED}, "
                   "ターゲット遺伝子への操作なし) から**再構築**したもの。オリジナルのバイト列ではない点に注意。")
    report.append(f"- kappa=0 レンダラチェックは 300 摂動全部ではなく、コスト削減のためランダム抽出した "
                   f"{N_SUBSAMPLE_PERTS} 摂動 x 3 コンテキストで実施。\n")

    report.append("## 1. |pred_lfc| > 5 の遺伝子数 (摂動 x コンテキスト集計)\n")
    for name, df in [("v4-k015 (全300)", df_v4), ("v1-recon (全300)", df_v1), (f"v4-kappa0 (抽出{N_SUBSAMPLE_PERTS})", df_k0)]:
        s = df["n_genes_lfc_gt5"]
        report.append(f"**{name}**: n_genes_lfc_gt5 across {len(df)} groups — "
                       f"mean={s.mean():.1f}, median={s.median():.0f}, max={s.max()}, "
                       f"groups_with_zero={int((s==0).sum())}/{len(df)}")
        flagged_rows = df[df["n_genes_lfc_gt5"] > 0]
        if len(flagged_rows):
            report.append(f"  - フラグ済み遺伝子の平均 predicted CPM: {flagged_rows['mean_pred_cpm_flagged'].mean():.4f}")
            report.append(f"  - フラグ済み遺伝子の平均 control CPM: {flagged_rows['mean_ctrl_cpm_flagged'].mean():.4f}")
        report.append("")

    report.append("### v4-k015: 上位10件 (n_genes_lfc_gt5 降順)\n")
    report.append(fmt_table(df_v4.sort_values("n_genes_lfc_gt5", ascending=False).head(10)))
    report.append("")
    report.append("### v1-recon: 上位10件 (n_genes_lfc_gt5 降順)\n")
    report.append(fmt_table(df_v1.sort_values("n_genes_lfc_gt5", ascending=False).head(10)))
    report.append("")

    report.append("## 2. Library size (total counts/cell) 分布\n")
    report.append(f"**実測対照細胞** (3 context 合計 n={len(ctrl_lib_all)}): {q(ctrl_lib_all)}")
    report.append(f"histogram:\n{hist_text(ctrl_lib_all, lib_bins)}\n")
    report.append(f"**v4-k015 予測細胞** (n={len(lib_v4)}): {q(lib_v4)}")
    report.append(f"histogram:\n{hist_text(lib_v4, lib_bins)}\n")
    report.append(f"**v1-recon 予測細胞** (n={len(lib_v1)}): {q(lib_v1)}")
    report.append(f"histogram:\n{hist_text(lib_v1, lib_bins)}\n")
    report.append(f"**v4-kappa0 予測細胞** (n={len(lib_k0)}): {q(lib_k0)}")
    report.append(f"histogram:\n{hist_text(lib_k0, lib_bins)}\n")

    report.append("## 3. kappa=0 (delta 不適用) でのレンダラ自体のノイズ\n")
    report.append("理論: kappa=0 では target 遺伝子の self_log2fc のみが適用され、他の 18,532 遺伝子への"
                   "意図的な delta はゼロ。total-restore ステップが遺伝子ローカルなら non-target 遺伝子の"
                   "pred_lfc はほぼ 0 に集中するはず。\n")
    report.append(f"**Target 遺伝子自身の pred_lfc** (n={len(target_lfc)}): {q(target_lfc)}")
    report.append(f"**Non-target 遺伝子の pred_lfc (全遺伝子)** (n={len(non_target_lfc)}): {q(non_target_lfc)}")
    frac_gt1 = float((np.abs(non_target_lfc) > 1.0).mean())
    frac_gt0_5 = float((np.abs(non_target_lfc) > 0.5).mean())
    report.append(f"non-target genes with |pred_lfc|>1.0: {frac_gt1*100:.3f}% / |pred_lfc|>0.5: {frac_gt0_5*100:.3f}%\n")
    frac_gate_gt1 = float((np.abs(non_target_lfc_gate) > 1.0).mean())
    report.append(f"**Non-target かつ real control CPM>={GATE_CPM_MIN} (gate該当) 遺伝子限定の pred_lfc** "
                   f"(n={len(non_target_lfc_gate)}): {q(non_target_lfc_gate)}")
    report.append(f"gate該当 non-target genes with |pred_lfc|>1.0: {frac_gate_gt1*100:.3f}%\n")
    report.append("→ 全遺伝子で見ると外れ値(-25〜-32)が数%出るが、これは cell_eval2 の実際の NMAE ゲート "
                   f"(`filter_gene_min_cpm_cell=5.0`, `cell_eval2/config.py` で確認済み) 対象**外**の低発現遺伝子"
                   "がほとんど。gate該当遺伝子に絞ると分布が大きく引き締まるかどうかが (c) の重要性の判定材料。\n")

    report.append(f"## 4. 400 細胞すべてで count=0 の遺伝子数 (全遺伝子 / gate該当のみ)\n")
    report.append(f"gate該当 = 実測対照 CPM >= {GATE_CPM_MIN} (`cell_eval2` の `filter_gene_min_cpm_cell` そのもの)\n")
    for name, df, allzero_tot, ngroups in [
        ("v4-k015 (全300)", df_v4, allzero_v4, ngroups_v4),
        ("v1-recon (全300)", df_v1, allzero_v1, ngroups_v1),
        (f"v4-kappa0 (抽出{N_SUBSAMPLE_PERTS})", df_k0, allzero_k0, ngroups_k0),
    ]:
        gate_allzero_tot = int(df["n_gate_allzero"].sum())
        gate_eligible_tot = int(df["n_gate_eligible"].sum())
        report.append(f"- **{name}**: 全遺伝子 all-zero 合計={allzero_tot} (平均{allzero_tot/ngroups:.1f}/群, "
                       f"総遺伝子数18,533) / gate該当 all-zero 合計={gate_allzero_tot} "
                       f"(平均{gate_allzero_tot/ngroups:.2f}/群, gate該当遺伝子数平均{gate_eligible_tot/ngroups:.0f}/群, "
                       f"gate該当中の zero化率={100*gate_allzero_tot/max(gate_eligible_tot,1):.3f}%)")
    report.append("")

    for name, arr in [("v4-k015", gate0_v4), ("v1-recon", gate0_v1), ("v4-kappa0", gate0_k0)]:
        if len(arr):
            report.append(f"**{name}: gate該当 all-zero 遺伝子の pred_lfc 分布** (n={len(arr)}): {q(arr)}")
        else:
            report.append(f"**{name}: gate該当 all-zero 遺伝子は0件**")
    report.append("")

    report.append("## 5. 結論: (a)/(b)/(c) の判定\n")
    report.append("**(a) 対数正規ジッター+Poisson の二重ノイズ**: v4 の設計にはブロードな対数正規ジッターは"
                   "存在しない (design point 4 で意図的に削除済み)。ただし機能的に同型の問題が別の形で存在する: "
                   "target/downstream の delta を `modified[:, gi] *= 2**log2fc` で実数値に**乗算**した後、"
                   "最後に `rng.poisson(modified)` で**もう一度**確率的に丸めている。実測対照細胞は既に元のシーケンシング由来の"
                   "Poisson的ノイズ(dropout)を含んでいるため、これは疑似的に二重ノイズになっている。ただしこの効果は"
                   "非ゲート(低発現)遺伝子で主に観測され、gate該当遺伝子での寄与は下の数字で判定。")
    report.append("**(b) total 未復元による組成ずれ**: v4 は明示的に `restore_factor` で total を復元しているため"
                   "文字通りの『未復元』ではない。しかし復元は**遺伝子ローカルではなく全遺伝子に一律**にかかるため、"
                   "target の自己抑制で失われた質量が、delta=0 の無関係な遺伝子も含めた**全 18,532 遺伝子に薄く再分配**"
                   "される。kappa=0 でも non-target 遺伝子の pred_lfc 中央値はほぼ0だが分散が広い"
                   "(上記 `Non-target 遺伝子の pred_lfc` 参照) のはこの一律再分配が主因ではなく、後述(c)の寄与が支配的"
                   "(中央値近傍は締まっているが裾が非対称に負側へ伸びている — 一律乗算なら分布全体が対称にシフトするはず)。")
    report.append("**(c) 全細胞ゼロによる lfc 暴走**: `cell_eval2` の `vcc2026` (v2) パスは "
                   "`clip_value=None` (pdex 由来の ±20 クリップなし、`cell_eval2/config.py` で確認) のため、"
                   "ある摂動群で対象遺伝子が400細胞全てゼロになると `log2((0+1e-9)/(control_cpm+1e-9))` が"
                   "無制限の負の外れ値としてそのまま NMAE 分子に乗る。ただし NMAE のゲートは実測対照 CPM>=5 の遺伝子に"
                   "限定される (`filter_gene_min_cpm_cell=5.0`)。gate該当遺伝子限定の all-zero 発生率と "
                   "pred_lfc 分布が上の表の通りで、v4-k015 が v1-recon / v4-kappa0 と比べてどれだけ悪化しているかが"
                   "定量的な主因判定になる。")
    report.append("\n**総合判定**: 数値は上記セクション3・4の実測値を参照。gate該当 all-zero 化率が "
                   "v4-k015 で v1-recon / v4-kappa0 より明確に高ければ、downstream delta (shrink*kappa) が"
                   "本来ゲート対象になる(=実データで有意な)遺伝子を人為的にゼロへ叩き落としていることが主因であり、"
                   "(c) と (a) の複合(delta乗算 → 平均が下がる → 再Poissonで0に落ちる)が真因である。"
                   "gate該当 all-zero 化率がどのバリアントでも同程度に低ければ、NMAE 1.398 は少数の外れ摂動"
                   "(pert)に集中している可能性が高く、`n_gate_allzero`列で該当摂動を特定する追加調査が必要。")

    report_text = "\n".join(report)
    REPORT_PATH.write_text(report_text)
    print(f"written {REPORT_PATH}")
    print(report_text)


if __name__ == "__main__":
    main()
