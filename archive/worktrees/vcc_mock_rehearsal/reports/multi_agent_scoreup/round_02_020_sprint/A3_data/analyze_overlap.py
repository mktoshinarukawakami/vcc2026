"""A3: shared-target counts across the built PB contexts (reads only small keys of each npz)."""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
CTX = ["K562_essential", "K562_gwps", "HCT116", "HEK293T", "RPE1", "Jurkat", "HepG2", "H1"]
X = 20
panel = set(pd.read_csv("/home/user/vcc/data/external/vcc_2026_controls/pert_counts.csv")["target_gene"].astype(str))

sets_all, sets_x, det = {}, {}, {}
for c in CTX:
    z = np.load(OUT / "pb" / f"{c}.npz")
    det[c] = z["detected"]
    t = z["targets"].astype(str)
    n = z["n_cells"]
    sets_all[c] = set(t)
    sets_x[c] = set(t[n >= X])

res = {"X": X, "per_context": {}, "pairwise_all": {}, f"pairwise_n_cells_ge{X}": {}, "multiway": {}}
for c in CTX:
    res["per_context"][c] = {"n_targets": len(sets_all[c]), f"n_ge{X}": len(sets_x[c]),
                             "vcc300_panel_overlap": len(sets_all[c] & panel),
                             f"vcc300_panel_overlap_ge{X}": len(sets_x[c] & panel)}
for a, b in itertools.combinations(CTX, 2):
    res["pairwise_all"][f"{a}&{b}"] = len(sets_all[a] & sets_all[b])
    res[f"pairwise_n_cells_ge{X}"][f"{a}&{b}"] = len(sets_x[a] & sets_x[b])
for k562 in ["K562_essential", "K562_gwps"]:
    four = [k562, "HCT116", "HEK293T", "RPE1"]
    s_all = set.intersection(*(sets_all[c] for c in four))
    s_x = set.intersection(*(sets_x[c] for c in four))
    res["multiway"][" & ".join(four)] = {"all": len(s_all), f"n_cells_ge{X}": len(s_x),
                                         "vcc300_panel_in_4way_all": len(s_all & panel)}
    seven = [k562, "HCT116", "HEK293T", "RPE1", "Jurkat", "HepG2"]
    res["multiway"][" & ".join(seven)] = {"all": len(set.intersection(*(sets_all[c] for c in seven))),
                                          f"n_cells_ge{X}": len(set.intersection(*(sets_x[c] for c in seven)))}
res["multiway"]["K562_essential & K562_gwps & HCT116 & HEK293T & RPE1"] = {
    "all": len(set.intersection(*(sets_all[c] for c in ["K562_essential", "K562_gwps", "HCT116", "HEK293T", "RPE1"])))}
res["multiway"]["HCT116 & HEK293T & RPE1 (3-way, no K562)"] = {
    "all": len(sets_all["HCT116"] & sets_all["HEK293T"] & sets_all["RPE1"]),
    f"n_cells_ge{X}": len(sets_x["HCT116"] & sets_x["HEK293T"] & sets_x["RPE1"])}
res["detected_gene_intersection"] = {
    "K562_essential&HCT116&HEK293T&RPE1": int(np.logical_and.reduce([det[c] for c in ["K562_essential", "HCT116", "HEK293T", "RPE1"]]).sum()),
    "K562_gwps&HCT116&HEK293T&RPE1": int(np.logical_and.reduce([det[c] for c in ["K562_gwps", "HCT116", "HEK293T", "RPE1"]]).sum()),
    "all_8_contexts": int(np.logical_and.reduce([det[c] for c in CTX]).sum()),
    "HCT116&HEK293T": int((det["HCT116"] & det["HEK293T"]).sum()),
}
(OUT / "shared_targets.json").write_text(json.dumps(res, indent=1))
mat = pd.DataFrame(0, index=CTX, columns=CTX)
for a in CTX:
    for b in CTX:
        mat.loc[a, b] = len(sets_all[a] & sets_all[b])
mat.to_csv(OUT / "shared_targets_pairwise_all.csv")
print(json.dumps(res["multiway"], indent=1)); print(res["detected_gene_intersection"]); print(json.dumps(res["per_context"]))
print(mat.to_string())
