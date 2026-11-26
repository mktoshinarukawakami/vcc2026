# Third-party notices

## kaipengm2/Virtual-Cell-Challenge-2026 (MIT License)

Source: https://github.com/kaipengm2/Virtual-Cell-Challenge-2026 (LICENSE read from
https://raw.githubusercontent.com/kaipengm2/Virtual-Cell-Challenge-2026/main/LICENSE).

Portions of the following files are ported from that repository:

| File | Ported part |
| --- | --- |
| `scripts/dual_moment_emitter.py` | `dual_moment_counts`, `repair_bulk_totals`, `seed_for` (verbatim from `model.py`); `control_template` / `desired_profile` adapted |
| `scripts/renderer_pds_topline.py` | `combine_weighted_mean` (adapted from `fuse_source_centered`) |
| `scripts/fusion_mechanism_check.py` | uses the adapted `combine_weighted_mean` |

```
MIT License

Copyright (c) 2026 Virtual Cell Challenge 2026 solution contributors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## Datasets (not included in this repository)

No dataset files are redistributed here. The pipeline reads them from the original sources:

| Dataset | License | Where to get it |
| --- | --- | --- |
| X-Atlas/Orion (Huang et al. 2025), HCT116 and HEK293T | CC BY-NC-SA 4.0 (non-commercial) | HuggingFace `Xaira-Therapeutics/X-Atlas-Orion` |
| Replogle et al. 2022 (K562 GWPS, K562/RPE1 essential) | CC BY 4.0 | figshare article 20029387 |
| Nadig et al. 2025 (Jurkat, HepG2) | see `configs/datasets.yaml` | figshare / publisher |
| DepMap Public 24Q4 | CC BY 4.0 | depmap.org |
| Virtual Cell Challenge 2026 control cells, gene and target lists | challenge terms | `vcc datasets download` (participants) |
