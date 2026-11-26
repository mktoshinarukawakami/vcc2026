"""Synthetic contexts obeying the A3 npz contract (test-only; no real data)."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

CONTEXTS = [  # context_id, dataset_id, cell_line, assay
    ("replogle_k562_gw", "replogle", "K562", "CRISPRi genome-wide"),
    ("nadig_k562", "nadig", "K562", "CRISPRi essential"),
    ("orion_hct116", "orion", "HCT116", "CRISPRi genome-wide"),
    ("orion_hek293t", "orion", "HEK293T", "CRISPRi genome-wide"),
    ("replogle_rpe1", "replogle", "RPE1", "CRISPRi essential"),
    ("nadig_jurkat", "nadig", "Jurkat", "CRISPRi essential"),
]


def make_world(seed=7, n_genes=400, n_targets=160, rank=6, noise=0.15):
    rng = np.random.default_rng(seed)
    genes = np.array([f"G{i:04d}" for i in range(n_genes)])
    # targets are a subset of the gene axis (own-gene exclusion is exercised) plus a few off-axis symbols
    targets = np.concatenate([genes[:n_targets - 4], np.array([f"OFFAXIS{i}" for i in range(4)])])
    programs = rng.normal(size=(rank, n_genes)) * (rng.random(n_genes) < 0.3)
    loadings = rng.normal(size=(len(targets), rank)) * rng.gamma(1.0, 1.0, size=(len(targets), 1))
    latent = loadings @ programs / np.sqrt(rank)                       # shared target-specific effect (log2)
    common = 0.4 * rng.normal(size=n_genes) * (rng.random(n_genes) < 0.2)   # shared across targets
    return dict(rng=rng, genes=genes, targets=targets, latent=latent, common=common, noise=noise)


def make_context(world, cid, k_ctx, drop_frac=0.1, detected_frac=0.98, with_total_umi=True):
    rng = np.random.default_rng(int(hashlib.sha256(cid.encode()).hexdigest()[:8], 16))
    genes, targets, latent = world["genes"], world["targets"], world["latent"]
    G = len(genes)
    ctrl = rng.lognormal(mean=1.5, sigma=1.5, size=G)
    ctrl = ctrl / ctrl.sum() * 1e6
    keep = np.sort(rng.choice(len(targets), size=int(len(targets) * (1 - drop_frac)), replace=False))
    gain = 0.6 + 0.8 * k_ctx
    ctx_shift = rng.normal(size=G) * 0.1
    eff = gain * latent[keep] + world["common"][None, :] + ctx_shift[None, :]
    eff += world["noise"] * rng.normal(size=eff.shape)
    gpos = {g: i for i, g in enumerate(genes)}
    for r, t in enumerate(targets[keep]):
        j = gpos.get(t)
        if j is not None:
            eff[r, j] = -2.5                                            # CRISPRi knockdown of the own gene
    cpm_t = ctrl[None, :] * np.exp2(eff)
    cpm_t = cpm_t / cpm_t.sum(axis=1, keepdims=True) * 1e6
    detected = rng.random(G) < detected_frac
    lfc = np.log2((cpm_t + 1) / (ctrl[None, :] + 1)).astype(np.float32)
    dcpm = (cpm_t - ctrl[None, :]).astype(np.float32)
    lfc[:, ~detected] = np.nan
    dcpm[:, ~detected] = np.nan
    ctrl_out = ctrl.astype(np.float32)
    ctrl_out[~detected] = np.nan
    n_cells = rng.integers(20, 300, size=len(keep))
    d = dict(targets=targets[keep], genes=genes, lfc=lfc, dcpm=dcpm, ctrl_cpm=ctrl_out, detected=detected,
             n_cells=n_cells)
    if with_total_umi:
        d["total_umi"] = (n_cells * 12000).astype(np.int64)
    return d


def write_world(root: Path, seed=7, contexts=CONTEXTS, registry_overrides=None, compressed=False):
    """Writes pb/<cid>.npz, source_registry.yaml, SHA256SUMS.txt and gene_names.csv under root."""
    world = make_world(seed)
    (root / "pb").mkdir(parents=True, exist_ok=True)
    reg, sums = [], []
    for k, (cid, ds, line, assay) in enumerate(contexts):
        d = make_context(world, cid, k / max(len(contexts) - 1, 1))
        p = root / "pb" / f"{cid}.npz"
        (np.savez_compressed if compressed else np.savez)(p, **d)
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        sums.append(f"{h}  pb/{cid}.npz")
        e = {"context_id": cid, "dataset_id": ds, "cell_line": line, "assay": assay, "npz": f"pb/{cid}.npz",
             "input_sha256": "0" * 64, "qc_status": "PASS", "allowed_role": "training+evaluation"}
        if registry_overrides and cid in registry_overrides:
            e.update(registry_overrides[cid])
        reg.append(e)
    import yaml
    (root / "source_registry.yaml").write_text(yaml.safe_dump({"contexts": reg}, sort_keys=False))
    (root / "SHA256SUMS.txt").write_text("\n".join(sums) + "\n")
    (root / "gene_names.csv").write_text("gene_name\n" + "\n".join(world["genes"]) + "\n")
    return world


def freeze(root: Path, extra_args=()):
    import freeze_split as fs
    out = root / "split_manifest.json"
    rc = fs.main(["--registry", str(root / "source_registry.yaml"), "--sha256sums", str(root / "SHA256SUMS.txt"),
                  "--gene-names", str(root / "gene_names.csv"), "--out", str(out), *extra_args])
    return rc, out


def load_manifest_unverified(path: Path) -> dict:
    return json.loads(Path(path).read_text())
