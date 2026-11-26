# z-ramp × |lfc|-bound-clip ordering (2026-09-10)

## Motivation

Mid-sweep diagnostic of the m_cap sweep showed the **|lfc| bound-clip, applied
AFTER z-ramp in the current pipeline, undoes z-ramp's amplification**:

- z-ramp lifts shrunk genes past the BH line → their |lfc| goes over the
  NTC-guide bound (~0.58 Jurkat / ~0.59 RPE1)
- the clip rounds them straight back to the bound
- `n_pred` after the clip stays pinned near ~49 (Jurkat) / ~46 (RPE1) vs
  `n_real` ~93 / ~78, regardless of m_cap (2.5 → 5.0 all clip at the same place)

Same logic as the promoter-override win: the clip's purpose is to kill
**sampling-noise spikes in the raw delta**, not the deliberate amplification
z-ramp adds. Fix = swap the order.

- current: `D → z-ramp → clip(±bound)`
- new:     `D → clip(±bound) → z-ramp`  (z-ramp output may exceed the bound)

## Sweep (pc=1e5, shrink 0.6, pdex harness, 3 seeds × 2 lines)

3-seed means, Δ vs `cur_mcap2.5` (= current pipeline):

### Jurkat  (n_real 93, bound 0.580)

| config | avg Δ | fid_raw Δ | nmae_raw Δ† | reach Δ | n_pred | p99/bound | null_gate |
|---|---|---|---|---|---|---|---|
| cur_mcap2.5      | —       | 0.2495  | 0.9444  | 0.1817 | 49  (0.53×) | 1.08 | 0 |
| clippre_mcap2.5  | −0.0038 | +0.0103 | +0.0059 | +0.001 | 79  (0.85×) | 1.00 | 0 |
| clippre_mcap3.5  | **+0.0021** | **+0.0381** | +0.0090 | +0.005 | 115 (1.24×) | 1.00 | 0 |

### RPE1  (n_real 78, bound 0.591)

| config | avg Δ | fid_raw Δ | nmae_raw Δ† | reach Δ | n_pred | p99/bound | null_gate |
|---|---|---|---|---|---|---|---|
| cur_mcap2.5      | —       | 0.2589  | 0.9614  | 0.1346 | 46  (0.59×) | 0.86 | 0 |
| clippre_mcap2.5  | −0.0033 | +0.0111 | +0.0039 | +0.005 | 69  (0.88×) | 0.86 | 0 |
| clippre_mcap3.5  | **+0.0037** | **+0.0428** | +0.0077 | −0.002 | 100 (1.28×) | 1.00 | 0 |

† nmae_raw: higher = worse (raw NMAE). PDS proxy (`pds_cosine`, not shown):
drops ~−0.026 (clippre_mcap2.5) to ~−0.043 (clippre_mcap3.5) on both lines.

## Findings

1. **Clip-order swap works mechanically.** n_pred recovers from ~0.55× n_real
   to ~0.87× (m_cap 2.5) or ~1.26× (m_cap 3.5).
2. **Guardrails clean.** |lfc| p99 stays **at or below the bound** in every
   clip-pre config (z-ramp on already-clipped deltas boosts small-δ genes
   modestly; the large genes already sit at the clip → p99 = bound). The
   "loose cap (bound×3)" contingency is **not needed**. null_gate = 0
   everywhere. nmae_raw degrades only mildly (+0.004 – +0.009).
3. **FID: `clippre_mcap3.5` is the biggest lever found** — fid_raw proxy
   +0.038 / +0.043 (vs +0.010 for m_cap 2.5). Largest FID move of the campaign.
4. **Composite: `clippre_mcap3.5` is net-positive on both lines**
   (avg +0.0021 / +0.0037). `clippre_mcap2.5` is net-negative — its FID gain
   doesn't cover the PDS/NMAE cost.
5. **PDS proxy drops ~−0.04** in the winning config. This is the risk: the
   current self-best's entire margin over "soba" is PDS (+0.0149 real). If the
   real-board PDS drops similarly this could be a wash on Overall despite FID
   recovery.

## PDS-drop diagnostic (mean pairwise cosine, cur vs clippre_mcap3.5)

`scripts/zramp_clip_order_cosine.py`. If clip-pre **flattens** the δ distribution
(large δ all rounded to the bound, z-ramp lifts only small δ) the target rows
become more parallel and cosine RISES; if the drop is just **over-calling**
noise, cosine barely moves.

| line | space | cur (zr→clip) | clippre_mc3.5 | Δcos |
|---|---|---|---|---|
| Jurkat | delta  | 0.03545 | 0.03709 | +0.00164 |
| Jurkat | pdsdir | 0.03882 | 0.04318 | +0.00436 |
| RPE1   | delta  | 0.01687 | 0.01916 | +0.00229 |
| RPE1   | pdsdir | 0.01738 | 0.02292 | +0.00554 |

**Verdict: over-calling, not flattening.** δ-space cosine is essentially
unchanged (+0.002); pdsdir-space rises only +0.004–0.006 — far too small to
explain the ~−0.04 PDS-proxy drop by shape change. The δ distribution is
preserved; the ~26 % surplus calls (n_pred 1.26× n_real, past the FID coverage
term's saturation at 1.0) are what dirties PDS.

→ Fix = pull `n_hat` down via `ramp_mult` (1.75 → 1.5 / 1.4) so n_pred lands
~1.0–1.1× n_real. Sweep running (`clippre_mc3.5_r1.5`, `clippre_mc3.5_r1.4`).

## Submission gate (user)

Submit only if the ramp_mult sweep's avg_score clearly beats the current
pipeline. If the harness avg gain is only ~+0.005, the real-LB PDS behaviour is
unpredictable (self-best margin is all PDS) and it likely cancels — hold in that
case.

## Open question

- fid_raw proxy 0.25→0.29 is **not on the real-LB scale** (0.468). Can't
  confirm "crosses 0.5" without a submission.

## ramp_mult follow-up (2026-09-10, partial — line then closed)

`clippre_mc3.5` at ramp_mult 1.75 / 1.5 / 1.4 (3 seeds; RPE1 r1.4 not run).

| line | config | avg | fid_raw | pds | reach_raw | n_pred / n_real |
|---|---|---|---|---|---|---|
| Jurkat | cur_mcap2.5      | 0.1701 | 0.2495 | 0.8293 | 0.1817 | 49 / 93 |
| Jurkat | clippre r1.75    | 0.1722 | 0.2876 | 0.7863 | 0.1862 | 115 / 93 |
| Jurkat | clippre r1.5     | 0.1700 | 0.2811 | 0.7895 | 0.1844 | 104 / 93 |
| Jurkat | clippre r1.4     | 0.1665 | 0.2750 | 0.7725 | 0.1881 | 99 / 93 |
| RPE1   | cur_mcap2.5      | 0.1116 | 0.2589 | 0.8453 | 0.1346 | 46 / 78 |
| RPE1   | clippre r1.75    | 0.1153 | 0.3017 | 0.8037 | 0.1322 | 100 / 78 |
| RPE1   | clippre r1.5     | 0.1153 | 0.2925 | 0.8134 | 0.1338 | 90 / 78 |

**Lowering ramp_mult does not recover PDS.** Jurkat PDS 0.786→0.790→0.773
as ramp_mult 1.75→1.5→1.4 (non-monotone, ~noise); avg peaks at r1.75 (+0.002 vs
current) and drops below current by r1.4. The PDS cost is **structural to
clip-pre**, not the surplus calls — the cosine diagnostic already showed δ-shape
is preserved, so the loss is elsewhere (likely: clip-pre lets z-ramp inflate a
wider, lower-|δ| gene set whose analytic-render CPM shifts smear the bulk
profile PDS reads).

**Line CLOSED.** Best clip-pre config = +0.002 harness avg, below the user's
+0.005 submission gate, against a self-best whose entire margin is PDS.

## What this run DID establish (feeds the REACH work)

REACH raw barely moved across every clip-pre config (Jurkat 0.182→0.186,
RPE1 0.135→0.133) despite n_pred going 49→115. **Coverage recovery does not
help REACH** — REACH is set by the *sign-confidence ordering* at the front of
the called set, not the depth. → next: confidence-tilted z-ramp amplitude.
