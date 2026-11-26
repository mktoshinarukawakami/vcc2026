# Instructions log

Standing practice from 2026-10-02 onward: every instruction received from
the user is logged here, dated, close to verbatim, so intent survives even
if conversation context gets compacted away. Retroactive entries below
reconstruct today's earlier instructions from the visible conversation;
entries from here on are logged as received, before acting on them.

---

## 2026-10-02 (retroactive, morning/midday)

nametake (K=500) real-LB result relayed: Overall 0.1335, PDS/MSE/NMAE
identical to fire oneday black, FID raw 0.505->0.482, REACH raw
0.131->0.161. Self-best stays fire oneday black. K=250 will not be
submitted. Requested:
1. Build K=2000 (gentler, today's 2nd slot): pb max diff 0, mean-of-CPM
   cosine 1.0, n_pred distribution (p10/50/90/min/max) per context.
   Predicted: PDS/MSE/NMAE unchanged, FID raw 0.495-0.505, REACH raw
   0.14-0.16.
2. K=500's full n_pred distribution (not just median) -- p10/50/90/min/max
   per context, plus how many targets have n_pred<300.
3. n_real distribution from real perturbed-cell data (H1/KOLF/Orion etc,
   whatever has real DE already computable) via the same pdex procedure
   as production -- p10/50/90/99/max. 50-target sample OK if memory-tight.
   Then: does source-data effect strength (K562/Orion) rank-correlate
   with n_real? Feeds a future per-target K design.
4. K562 audit numbers (a)(b)(c) -- repeated request (said "unanswered"
   despite having been sent twice already in this conversation).

## 2026-10-02 (retroactive, afternoon)

K=2000 submitted by the assistant as "nalgene" (user provided token +
model name, said they thought the API key was still valid -- it was).

Then: nametake interpretation + 3 more items, priority 1->4:
1. (Originally stated as "already given" but not found in context --
   clarified on request, see the full restated version below.)
2. Source-agreement pb amplitude allocation (tomorrow's slot B, pb-only,
   fire oneday black base): per-target A_p = mean pairwise centered
   cosine among sources covering that target (single-source targets get
   the panel median A_p). w_p = clip(max(A_p,0.02)^0.75, [0.5,2]),
   renormalized so total pb energy (sum ||delta||^2) is unchanged.
   Multiply each target's current pb norm by w_p; direction and CPM side
   untouched. Checks: CPM matches fire oneday black, diff-space cosine
   min>=0.98, rho + pb-norm per context, w_p distribution (10/50/90
   percentile, count clipped). Predicted: PDS 0.818+-0.002, MSE raw
   0.945-0.957.
3. LOCO (leave-one-cell-line-out) benchmark, pseudobulk only (no
   rendering): for every cell line with real delta available (K562 GWPS,
   HCT116, HEK293T, H1, KOLF2.1J, CD4), hold one out, predict its delta
   from the rest with the current recipe (sign vote, shrinkage, common-
   component removal), using ALL targets shared between the held-out line
   and the remaining sources (not limited to the official 300). Metrics,
   by quartile of the TRUE held-out effect strength: (a) centered cosine,
   (b) sign accuracy on the true top-200 genes by |z|, (c) fraction of
   the true top-200 genes landing in the predicted top-500. Baseline with
   the current 3 sources first, then one more table per added source. The
   existing K562-GWPS-vs-essential/Orion centered-cosine numbers can be
   reported as part of this table.
4. LINCS L1000 coverage check, small downloads only: look for gene
   KO/KD consensus signatures (SigCom LINCS, L2S2 CRISPR KO up/down gene
   sets, LINCS L1000 Consensus Signatures CRISPR perturbagens LDS-1586).
   Do NOT download full Level-5 data (tens of GB). No URL is in
   configs/datasets.yaml -- report the found URL + file size BEFORE
   fetching, per the standing data-source-verification rule. Report: how
   many of the official 300 have a signature, gene coverage (measured 978
   vs inferred ~12,000), sign-only vs numeric. If obtained, add as another
   source to item 3's LOCO table.

Deferred: 2-50kb promoter-neighbour expansion, rank-based CPM amplitude
correction, norm13. Production rehearsal (10/15 deadline) proceeds in
parallel with all of the above.

Item 1 (missing from context) restated in full on request -- the
"weak dispersion f-sweep": extends Step-1 pairswap with an intensity knob
f in [0,1] (Bernoulli probability per gene/pair that a pair actually gets
swapped; f=1.0 = the exact nametake/K=500 mechanism, f=0 = no-op). Goal:
stop scattering non-top-K genes until NOT significant; instead widen their
p-value while STAYING significant (protects n_pred/FID) so the true top-K
genes float to the front of REACH's own ordering (significant first ->
adj_p asc -> p asc -> |lfc| desc), improving REACH without paying FID's
under-calling penalty. K fixed at 500, base = fire oneday black. Sweep
f={0,0.05,0.1,0.2,0.3,0.5,1.0}, context A only, 60-target sample OK for
time; per f: (a) n_pred p10/50/90/min, (b) REACH-order-top500 vs
confidence-top500 (|predicted lfc| rank) overlap fraction (median per
target), (c) pb max diff (must be 0) + mean-of-CPM cosine (must be 1.0).
Also report (f=0 only): median per-target count of p_value==0 ties, and
state the confidence-rank basis in one line. Selection rule: among f
keeping n_pred's p10>=4000, pick the f maximizing (b); if none qualifies
or (b) barely rises anywhere, stop and show the table, user decides.

Sweep run (`scripts/pairswap_f_sweep.py`, `reports/pairswap_f_sweep.md`):
f=0.00 (p10=5868,overlap=0.455) / 0.05 (4915,0.486) / 0.10 (3801,0.516) /
0.20 (1631,0.567) / 0.30 (652,0.602) / 0.50 (339,0.647) / 1.00 (482,0.581,
non-monotonic reversal vs f=0.5). Auto-verdict (script's own threshold):
f=0.05. f=0 p_value==0 median tie count and confidence-rank basis
(|predicted lfc|) reported per spec.

## 2026-10-02 (verbatim, this instruction)

"判断します。(a) の変形で、f=0.2 でビルドしてください。f=0.05 ではありません。

理由:
- 私の基準（p10 >= 4000）は厳しすぎました。nalgene（n_pred 1,200-1,550）の実測で FID の下げ幅は 0.007 だったので、
  n_pred 2,450 なら FID の損は 0.004 程度の見込みです。
- overlap の伸び（0.455 -> 0.567）から換算した REACH の得は +0.027 程度で、差し引きが最も良いのが f=0.2 です。
- f=1.0 での逆転は、再実行しなくて構いません。f=0.5 のほうが n_pred が少ない（523 対 722）ことから、
  全ペア入れ替えでは細胞が 0/2 倍の二山になり、高発現遺伝子で Wilcoxon が順位の偏りを拾っている、と解釈しています。
  この解釈を reports/pairswap_f_sweep.md に1段落で残しておいてください。

【明日の枠A: pairswap K=500, f=0.2】
- fire oneday black ベースで全コンテキストをビルド。
- 確認: pb 最大差分 0、mean-of-CPM cosine 1.0、n_pred の 10/50/90 パーセンタイルと最小値（コンテキスト別、全 300 ターゲット）。
- 事前予測（記録）: PDS/MSE/NMAE は fire oneday black と完全に同じ、FID raw 0.499-0.503、REACH raw 0.150-0.160、
  Overall 0.1415-0.1445。
- この提出の結果がどうであれ、散らし（pairswap）の路線はここで打ち切ります。追加のスイープはしません。

ビルドを仕掛けたら、すぐ次に進んでください:
【2】一致度による pb 振幅の配分（明日の枠B）
【3】LOCO ベンチマーク（最優先の本命。K562 監査の数値もここに含めてください）
【4】LINCS のカバレッジ確認

また、今後は受け取った指示を reports/instructions_log.md に日付つきで追記してください（文脈が圧縮されても読み直せるように）。"

Action: build f=0.2 (3 contexts, 300 targets, K=500, fire-oneday-black
base) now; pairswap/scatter line CLOSED after this submission regardless
of result -- no further f-sweeps. Then proceed through items 2, 3
(highest priority -- include the K562 audit numbers as part of this
table), 4 in order.

## 2026-10-02 (progress note, item 1 and 2 complete)

f=0.2 full build completed and recorded (invariants exact, n_pred in the
predicted range) -- ready for tomorrow's Slot A, not submitted.

Item 2 (source-agreement pb-amplitude weighting) completed after THREE
bug fixes (symbol-vs-Ensembl for targets; wrong axis_pos dict -- needed
the canonical 18,102-gene Ensembl axis, not our own 18,533-gene axis;
and the new discovery that gene_names.csv's own 18,533-gene axis is
itself symbol-keyed, not Ensembl, so passing it directly as the remap's
local_genes gave silent all-zero vectors that looked like real coverage).
Confirmed fixed via a standalone non-zero-norm check before the full
build. Results recorded in self_best_checksums.md -- ready for tomorrow's
Slot B, not submitted.

Now starting item 3 (LOCO benchmark, highest priority): investigating
what real-delta data exists per cell line before writing any code.

## 2026-10-02 (progress note, item 3 baseline complete)

LOCO benchmark (scripts/loco_benchmark.py) done for the 3-source baseline
plus +H1. Found and fixed a real pseudocount bug mid-run (sub-chance sign
accuracy traced to small-cell-count orion targets' genuine zero-count
sampling noise exploding into spurious -33-magnitude deltas under a
negligible 1e-9 pseudocount -- same root-cause class as the earlier
K562-GWPS-bulk finding). Fixed with shrink_cpm_toward_control(pc=1e5) +
control-CPM>=5 gate; verified via direct trace before re-running. Post-
fix: sign accuracy at/above chance everywhere, rising monotonically with
true-effect quartile (K562 0.505->0.685, HCT116 0.480->0.575, HEK293T
0.475->0.570) -- a sane, working result. Adding H1 as a 4th source is a
near-total no-op for the other 3 (every number moves <=0.002); H1's own
held-out quality is modest (cos 0.069, sign_acc 0.525) with a flatter
quartile rise than the other lines. Full numbers and synthesis in
self_best_checksums.md. KOLF2.1J excluded (0-byte file). CD4 next.

## 2026-10-02 (progress note, item 3 complete with CD4)

Added CD4 (GSE314342) as a 5th source. Mixed-to-modest effect on the
other 4 lines (meaningfully helps H1, modestly helps K562, neutral for
HCT116/HEK293T); CD4's own held-out quality is the weakest of all 5 lines
tested, barely above chance even in its strongest quartile -- consistent
with CD4+ T cells being a genuinely distinct lineage from the others.
Item 3's planned scope (baseline + 2 sources) is now complete. Moving to
item 4 (LINCS L1000 coverage check) -- requires web research for a
small-file URL, reporting it + file size before any download, per the
standing data-source-verification rule.

## 2026-10-02 (progress note, item 4)

Researched and reported 2 candidates (Harmonizome CRISPR KO, 3.4MB;
figshare/dhimmel shRNA-era knockdown, 54.9MB) with sizes before
downloading. User said "bで進めてください" (proceed with option b: hold
both until a more direct link) and supplied the Harmonizome direct URL
themselves; asked to download+process both.

Harmonizome CRISPR KO: fully resolved, 82/300 panel coverage, sign-only.
figshare shRNA: downloaded but BLOCKED on an undocumented integer
"perturbagen" ID scheme that doesn't match entrez_gene_id or pert_id --
could not find the lookup table, panel coverage not computable. Parked,
not wired into LOCO. This closes out the originally-planned items 1-4
for this round.

## 2026-10-02 (user's perturbagen-ID hypothesis test)

User hypothesized perturbagen integer ID = Entrez Gene ID of the
knocked-down target, gave a 3-step verification protocol (all must pass
to adopt) using NCBI's official gene_info. Step 1 passed exactly (2/9/16/18
-> A2M/NAT1/AARS1/ABAT as predicted). Step 2 (self-knockdown check)
borderline: median self z=-0.88 clearly negative, but 67.9% negative vs
the user's own 70% bar. Step 3 passed cleanly (978 measured + 6489
imputed = 7467 output genes, all valid Entrez). Per the user's own "all
must pass" rule, this does NOT pass -- reported precisely, left parked.

Also answered: does the pseudocount bug affect production submissions?
No extreme exposure (V11_PSEUDO_COUNT always >=30,000 in every actual
build, never the raw 1e-9 case; z-ramp clip bounds the final delta to
~0.49-0.53 regardless) but the SAME mechanism exists in diminished form
pre-clip (a 56-cell trace: -33 with no shrinkage -> -3.5 with pc=1e5 --
reduced, not eliminated), which could still skew the sign-vote's
magnitude-weighting for low-cell-count targets before the clip catches
the final output. Not quantified how often this bites in the official
300 panel -- flagged as a possible follow-up, not investigated.

## 2026-10-02 (user's PASS override + low-cell-count follow-up request)

User's verbatim message: "Regarding Candidate 1 (Figshare data): I accept
the results. A fraction of 67.9% with a median z-score of -0.88 is a
sufficiently strong biological signal for our purposes. Treat this as a
PASS and proceed with the integration and ID mapping. Regarding the
pseudocount / low cell count issue: Yes, please proceed with the
targeted follow-up. I want you to investigate and quantify how often low
cell counts actually distort the pre-clip sign-vote computation in the
official 300-panel (e.g., identifying specific Orion/K562 targets with
problematically low cell counts). Please report the findings."

Two actions taken: (1) built `scripts/lincs_shrna_integration.py`,
integrated LINCS_shRNA (figshare/dhimmel) as a 6th LOCO source (measured-
only + measured+imputed variants) -- see `reports/lincs_shrna_integration.md`
and the matching section in `reports/self_best_checksums.md`. Verdict:
does NOT clear the bar as a useful vote source (own held-out sign
accuracy ~0.50-0.51, no effect-strength gradient, doesn't help any other
source's held-out quality) -- parked. (2) quantified the low-cell-count
distortion: cell-count distributions for the official 300-panel (HCT116
min=3/median=149, HEK293T min=4/median=200, K562-GWPS min=13/median=169),
named the specific worst-case targets, and ran a direct pc=1e5-vs-pc=1e7
`combine_vote` sensitivity check on 3 of them (C5orf22, IL10RB, MAN2A1):
0/18,102 sign flips in every case, but cosine between the two pseudocount
settings' vote outputs ranges 0.42-0.81 -- confirms "sign-robust,
magnitude-distorted" generalizes across all 3 tested targets. Full
writeup in `reports/self_best_checksums.md`.

## 2026-10-02/03 (user: submit Slot A once the submission limit resets)

User supplied a fresh VCC_TOKEN and asked to submit the already-built,
not-yet-submitted "Slot A" pairswap f=0.2 build once the daily
submission limit reset, with model name "lunch pack". `vcc whoami`
confirmed "ready to submit" immediately (limit already reset).

`vcc prep` on this build (17.9GB h5ad, nnz=2,240,530,148) was killed
twice in a row by Claude Code's own background-shell memory-pressure
reaper (idle-session low-memory protection, not an OOM in prep itself)
before any progress was logged. User asked for a root-cause
investigation BEFORE retrying (header-only h5py inspection + reading
the installed `vcc-cli` source, no heavy computation) -- found: this
file is structurally lighter than fire-oneday-black's own h5ad (fewer
nonzeros), the ~57GiB estimate is a documented, already-precedented
sparse-astype-copy cost (not dense expansion, not file-specific), and
the determining factor for the reaper kill is the harness's own
background-job tracking + idle session, not the data. Full writeup in
`reports/self_best_checksums.md`.

User said "retryしてください。頑張ってください" -- retried via
`nohup ... & disown` (detached from harness tracking) + active
foreground polling instead of ending the turn. Completed cleanly this
time (peak ~25GB RSS + ~23GB swap, matching the ~57GB estimate).
Submitted: entry `rfyS6jAViOuw81seD202`, model "lunch pack". This
closes out the pairswap/scatter line per the user's earlier standing
instruction (2026-10-02: "この提出の結果がどうであれ、散らし
（pairswap）の路線はここで打ち切ります。追加のスイープはしません。") --
no further f-sweeps or K changes regardless of this result.

## 2026-10-03 (lunch pack result + today's Slot B + tomorrow's 2 candidates + LOCO MSE-gain spec)

User's verbatim instruction (translated structure, exact numbers kept):

lunch pack (pairswap K=500 f=0.2) result: Overall 0.1412. PDS 0.818 /
MSE 0.957 unchanged, FID 0.503, REACH 0.140, JAC 0.028. Self-best stays
fire oneday black (0.1421). As decided in advance, the pairswap line
for manipulating REACH ordering is CLOSED. Keep the pairswap
IMPLEMENTATION in the repo (for future use raising the MSE ceiling
claim). Please record this.

【1】Today's Slot B: submit the already-prepped source-agreement
pb-amplitude weighting file (A^0.75, clip [0.5,2]). Pre-registered
prediction: PDS 0.818±0.002, MSE raw 0.945-0.957. Judge ONLY on the MSE
column.

【2】Report (repeats prior instruction's item 1): (a) fire-oneday-black's
B, claim, rho per context, and what's used as a stand-in for C_p. (b)
distribution of per-target pb-delta norms (p10/50/90/99, max, max/median)
before and after clip/shrink/z-ramp. (c) fraction of Ĉ_p genes with
control CPM < 5. (d) conclusion of the vcc-prep memory investigation
(cause + how it was gotten through this time).

【3】Build 2 candidates for tomorrow (both on fire-oneday-black base,
pb-only, CPM side unchanged):
  Candidate X: pairswap (full pairs) restricted to genes NOT under test
  (control CPM<5) only, + uniform pb-norm x1.5. rho (stand-in) must not
  exceed 1 -- if it would, reduce the multiplier to the largest one that
  keeps rho<=1 and report that multiplier. Pre-registered: PDS
  0.818±0.003, MSE raw 0.930-0.945, DE metrics same as fire-oneday-black.
  Candidate Y: strengthen agreement weighting (max(A_p,0.02)^1.0, energy-
  renormalized, clip [0.33,3]). Only submit tomorrow if today's Slot B's
  MSE beats 0.957; otherwise do not submit it.
  Both: diff-space cosine min >= 0.98, CPM side matches fire-oneday-black
  exactly, report rho and pb-norm per context.

【4】Add an MSE-type metric to LOCO (repeats prior instruction's item 4):
  gain = 2*sum(ehat_p . e_p) / sum(||e_p||^2), at budgets beta=0.1 and
  0.25, compared across 4 weighting schemes (current / A^0.75 / A^1.0 /
  proportional-to-true-effect-strength), with and without clipping.
  Also report what % of total energy the top-10%-by-true-effect-strength
  targets hold. Once this is in hand, decide whether to build Candidate Z
  (pb-side only, no clip).

Priority order: 1 -> 2 -> 3 -> 4. LINCS integration and production
rehearsal to proceed in parallel during any idle time.

## 2026-10-03 (potato gratin result; new LOCO MSE-proxy measuring-stick spec; candidate X build)

potato gratin (source-agreement A^0.75, clip [0.5,2]) result: Overall
0.1408. PDS raw 0.820, MSE raw 0.969 (WORSE than fire-oneday-black's
0.957). Pre-registered prediction (MSE 0.945-0.957) MISSED. Verdict:
source-agreement weighting REJECTED, candidate Y (A^1.0 strengthened
version) CANCELLED (was conditional on potato gratin beating 0.957,
which it didn't). Self-best stays fire oneday black (0.1421).

New instruction, priority order 【6】build-kickoff -> 【1】【2】-> 【3】
【4】-> 【5】:

【1】Build an MSE-proxy measuring stick in LOCO (highest priority after
kicking off 6's build): for a held-out cell line X, true b = its real
pseudobulk delta (log1p(CP50K) space, vs its own control), predicted
b_hat = the production recipe's own prediction for that line (via LOCO).
mse_proxy = sum_p ||b_hat_p - b_p||^2 / sum_p ||b_p - b_ctrl||^2 (ratio of
sums, excluding each target's own gene). Also report centered versions
(subtract per-target mean from both b_hat and b to get epsilon_hat/
epsilon): c_agg = sum(epsilon_hat . epsilon) / (||epsilon_hat|| *
||epsilon||), and a = ||epsilon_hat|| / ||epsilon||. Use ALL shared
targets, not just the official 300. No cell rendering.

【2】Validate the measuring stick BEFORE using it to decide anything
(no candidate gets submitted based on this proxy until it passes): does
LOCO reproduce 3 known real-LB facts? (i) scaling pb magnitude x0.65/
0.9/1.0/1.15 monotonically improves up to x1.15. (ii) source-agreement
weighting (potato gratin's exact recipe) makes it WORSE. (iii) the
pc=1e6-direction + pc=1e5-magnitude hybrid beats pc=1e5 alone. LOCO has
no jackknife correction term, so the OPTIMAL MAGNITUDE point may shift --
only the ORDERING needs to match. All 3 match = "validated"; report
precisely which ones fail if not.

【3】Decompose where the recipe misses, per held-out line: (a) bin
targets into deciles by TRUE energy (||epsilon_p||^2); report %
true-energy share, % predicted-energy share, and within-decile cosine
per decile; what % of true energy the top-10%-by-true-energy targets
hold. (b) same breakdown by GENE direction (does predicted energy load
onto genes where the true |delta| is large).

【4】Leave-one-mechanism-out ablation (pb side only, compared via LOCO's
mse_proxy and c_agg): baseline = current recipe. Remove one at a time:
no clip / no z-ramp / no pseudocount-shrink / no anti_share(0.75) / no
ctrl_cov_deflate(k=20) / no donor-SVD-4. Plus one more: "simple average"
= equal-weight mean of each source's raw log1p(CP50K) delta, no
processing at all. For each, rescale magnitude to whatever minimizes
mse_proxy and report that scale factor before comparing.

【5】Per-target predictability: g_p = epsilon_hat_p . epsilon_p /
||epsilon_hat_p|| (a per-target contribution score). Rank-correlate
against: 3-source agreement A_p, source magnitude, Orion-only (2
lineages) agreement, K562 magnitude, number of significant genes in the
sources. Which best predicts g_p? If A_p correlates NEGATIVELY,
investigate why (e.g. K562 reconstruction noise).

【6】Tomorrow's Slot A, candidate X (kick off the BUILD first, before
items 1/2): pairswap (full pairs) restricted to genes NOT under test
(control CPM<5) only + uniform pb-norm x1.5, fire-oneday-black base.
Before building, report: fire-oneday-black's B/claim/rho per context,
what's used as the C_p stand-in, and claim AFTER the pairswap. If rho
(stand-in) would exceed 1, reduce the multiplier to the largest one that
keeps it <=1 and report that multiplier. Pre-registered: PDS 0.818+-
0.003, MSE raw 0.930-0.945, DE metrics same as fire-oneday-black.

Also asked: one-line conclusion of the vcc-prep memory issue (cause +
how it was gotten through this time) -- already answered in the prior
turn, repeating for this log: the ~57-62GiB estimate is a documented,
non-file-specific sparse-astype-copy cost; the actual blocker was Claude
Code's own idle-session background-job reaper, fixed by running prep via
nohup+disown with active foreground polling instead of ending the turn.

## 2026-10-03 (measuring stick redefined: c_agg, not mse_proxy; items 3/4/5 resumed; 2 builds spec'd)

User confirmed the mse_proxy verdict was correct and will not be used,
but gave the theoretical reason AND a replacement measuring stick:

Reason: production MSE's numerator, while rho<1, is approximately
1 - 2*sum(ehat.e)/sum(D) -- magnitude is already capped by claim, so the
LOCAL quantity to compare is "sum(ehat.e) at matched energy", i.e. c_agg.
c_agg is scale-invariant, so validation item (i) (the magnitude sweep)
was meaningless and is WITHDRAWN. LOCO's own observed c_agg range
(0.03-0.15) is stated to be consistent with a real-LB-backed-out value
of ~0.06.

【1】Re-validate using c_agg. Real-LB facts translated into "improvement
per unit size": pc1e6-alone 0.0011 < pc3e5-alone 0.0015 < pc1e5-alone
0.0016 < hybrid 0.0017 < fire-oneday-black 0.0019; potato-gratin 0.0014.
Validation checks (only the ones with a clear gap):
  (A) hybrid's c_agg clearly higher than pc1e6-alone's
  (B) agreement-weighting (potato gratin) lowers c_agg
  (C) pc1e5-alone's c_agg higher than pc1e6-alone's
Report pass/fail per held-out line (4 lines; H1's 300-target result is
reference-only, not load-bearing). Fix donor_svd(4)'s cost by
stratifying targets by effect strength down to a 2000-target sample,
and confirm that subsampling doesn't change the no-SVD recipe's c_agg
materially (sampled vs full should closely agree).

【2】Resume items 3/4/5 using c_agg instead of mse_proxy, plus a new
item 6:
 (3) true-energy decile breakdown: % true-energy share, % predicted-
     energy share, within-decile cosine, per decile; same breakdown by
     gene direction.
 (4) [MOST IMPORTANT TABLE] leave-one-mechanism-out ablation via c_agg:
     no clip / no z-ramp / no pc-shrink / no anti_share(0.75) / no
     ctrl_cov_deflate(k=20) / no donor_svd(4); plus "simple average" (no
     processing at all, equal-weight mean of each source's raw log1p
     (CP50K) delta). If simple-average's c_agg is much higher than the
     current recipe's, that implicates the pb-side processing itself.
 (5) per-target g_p rank-correlated against: 3-source agreement A_p,
     source magnitude, Orion-only (2 lineages) agreement, K562
     magnitude, number of significant genes in sources.
 (6) per-target-norm-only c_agg sweep (direction fixed to pc1e6):
     pc1e6/pc3e5/pc1e5/pc3e4/pc1e4/no-shrink.

【3】Redo the earlier item (c): not "fraction of genes" but "fraction of
Ĉ_p's jackknife SUM contributed by genes under 5 CPM in control", for
fire-oneday-black context A, a 30-target sample is fine.

【4】Tomorrow's 2 candidates (both fire-oneday-black base, pb-only, CPM
unchanged):
  Slot A, candidate X (pairswap on untested genes only + pb-norm x1.5):
  before building, report B/claim/rho per context, the C_p stand-in,
  and claim AFTER the pairswap; if rho would exceed 1, reduce the
  multiplier and report it. Pre-registered: PDS 0.818+-0.003, MSE raw
  0.930-0.945.
  Slot B, candidate (allocation-only change): keep fire-oneday-black's
  own DIRECTION, swap the per-target NORM construction to the pc=3e4
  version, renormalize total energy (sum||delta||^2) to match fire-
  oneday-black exactly. Pre-registered: PDS 0.818+-0.003, MSE raw
  0.950-0.957. If item [2](6)'s results come in first and pc=3e4 is bad,
  swap in whichever pc tests best instead.
  Both: diff-space cosine min >=0.98, CPM side matching fire-oneday-
  black, report rho and pb-norm per context.

Also: still owed the per-stage pb-delta-norm table for fire-oneday-black
once context C's z-ramp finishes (carried over from the prior turn).

## 2026-10-04 (candidate X design fix: collapse-k test before build; build gate; LOCO rerun order; show-me items)

User verbatim-structure: pairs-swap cannot raise per-cell variance enough
for untested genes (mean mu<0.25, pairs give mu->mu(1+mu) only). Collapsing
k cells into one gives variance mu(1+(k-1)mu), so k must grow.

【1】Small test before full render, context A, 20 targets, 10-15 min. On
fire-oneday-black rendered counts, applied ONLY to untested genes (control
CPM<5): (a) 2-cell pair swap, (b) k=20 collapse (400 cells into groups of
20, per-gene random destination cell), (c) k=100. Report: median C_hat_p
and claim ratio (median ~0.475 expected currently); share of C_hat from
untested genes before/after; max pb diff (0 expected); per-cell library
size change (max rel, std); mean-of-CPM cosine; n_pred change on tested
genes (~0 expected). Choose the gentlest option with median C_hat/C_p >=1.0.
If (c) fails, stop and show table. If n_pred changes >=2%, stop and report.

【2】Full build (if 【1】picks a design, proceed without waiting): apply
chosen design all contexts, pb norm x m, m=min(1.5, sqrt(0.95*newclaim/B))
per context, take min of 3. Post-render rho check; if B/claim>1 in any
context, report first (do not silently rerun). Checks: diff-space cosine
min>=0.98, mean-of-CPM cosine, n_pred distribution, rho/B/claim per
context. Prediction: PDS 0.818+-0.003, MSE raw ~ 1.002-0.045*m, DE similar.
prep via nohup+disown+foreground polling.

【3】LOCO rerun only after build and prep finish (memory). OOM-safe: one
held-out line at a time, float32, stratified 2000 targets, write each
ablation to disk. Priority: item 4 (ablate one processing step + simple
average) -> item 6 (per-target norm choice) -> item 3 -> item 5.

【4】Show first: LOCO item 1 (A)(B)(C) pass/fail and per-line c_agg, donor_svd
result; per-stage norm table for fire-oneday-black if context C is done.

## 2026-10-04 (choose option 2: m re-derivation; donor-SVD pre-build report in parallel; n_pred baseline B/C)

Instruction (verbatim structure): 2 chosen with conditions. (1) From existing
renders, table of B and claim per context at m=1.0 and m=1.39; fit B~m^alpha;
find max m with B/claim<=0.95 in all contexts; if m>=1.2 render at that m,
check (B/claim<=1, diff-cos min>=0.98, mean-of-CPM cos, n_pred), then prep;
if m<1.2 stop (option 3), report table only. Predicted MSE raw ~1.002-0.045m,
PDS 0.818+-0.003. (2) Reason for not picking option 1: collapse-only at pb x1.0
does not move MSE while rho<1 (pairswap 4 submissions). (3) In parallel, start
donor-SVD-removal pre-build report now (cheap computations only): which matrix
production donor_svd-4 acts on, SVD-on vs off per-target cosine (median, p10),
share of pb energy removed by the 4 components. fire-oneday-black n_pred
baseline for contexts B and C from a 60-target sample, not concurrently with
render or prep. (4) Priority if time is short: donor-SVD removal first; candX
can move to tomorrow. Report must include the numbers that led to the 3-option
choice (what happened in the full render).

## 2026-10-04 evening (mid-turn message): donor-SVD removal tonight; A near-TSS suppression 2-50kb for slot A; B target expression survey; C thin-target list; D validation-data survey (no download)
Priority: tonight's donor-SVD removal -> tomorrow's slot A (A-rule build) -> A build -> B, C -> D -> LOCO item 4.

## 2026-10-05 decision: today's 2 slots. Slot A = donor-SVD removal (build + submit today, pb-only, doctorpepper base, k=100, same per-target norms, CPM unchanged). Slot B = near-TSS 2-50kb rule (single change, doctorpepper base, m=1.386). Stop only on B/claim>1 or diff-cos median<0.98 / >10 targets <0.9 per ctx. Keep raw counts pre/post collapse for self-best until replaced. Heavy jobs sequential.
## 2026-10-05 evening: Step 2 bundling abandoned (overlap 0.091->0.098); K=8 abandoned. Slot A = k=200 on otafuku base, per-context m (A 1.54, B 1.68, C 1.68; cap 1.7). Slot B = pb norm reweighting w=(n/med)^2 clip [0.33,3], energy-normalised, k=100, m=1.386.

## 2026-10-05/06 audit request (no new render, prep or submission; light analysis only)
Audit to choose the next single-variable real-leaderboard experiment. Scope: (1) confirm current base and the data path (K562 source, pseudocounts, source coverage 0/1/2/3, symbol/Ensembl losses, donor-SVD and anti-share target sets); (2) per-target signal-strength table with noise correction only where replicate or SE information exists, never fabricated from bulk; (3) audit the D/E/F gates against the installed scoring code; (4) report facts, unknowns, the largest diagnostic finding, and one next single-variable experiment with adopt/reject rules. Priority: handover s2.4 and s2.9 rejected lines stay rejected without new evidence; handover s7 items are unverified and must not be quoted as fact; prefer ledger and code over the handover; heavy jobs not in parallel; reuse existing pseudobulk, D matrices and logs.

## 2026-10-06 instruction: K562-missing pb amplitude experiment (lambda=0.78 on the 29 two-source targets), against otafuku sauce.
Steps: (1) light checks and corrections: reconcile the K562 correlation table (-0.82 vs +0.83), re-confirm top-30 composition from the actual otafuku pb input, separate pc1e5 norm path from pc3e5 direction, label the signal table as an NTC-SE proxy, use all official genes without the 5 CPM filter for MSE-side norms and the DE set separately, reconcile posterior wall / otafuku / slot A records into the master ledger with sources, record cell-eval2 bundle and rule/config info without changing the environment (0.15 vs 0.16 not verified here). (2) one candidate: lambda=0.78 on the 29 K562-missing targets only, other targets 1, same for all contexts. (3) match B to otafuku's B per context by a common scalar, with the tolerance and procedure fixed before rendering; no push to 0.95. (4) render sequentially, check gates, DE LFC quantiles, sign flips, n_pred per target, cell-total changes, amplitude changes per group. (5) prep, report; no new submission in this instruction. Success or failure is recorded as "reducing allocation to the 29 targets was better/worse"; no conclusion that normalisation under missing sources is a bug.
Pre-render procedure for lambda experiment (fixed before any render): reference B_ref = otafuku B per context from its build log (A 0.180511, B 0.170748, C 0.174876). Render 1 with lambda=0.78 on the 29 K562-missing targets and common scalar s=1. If |B/B_ref - 1| <= 1% in all contexts, accept Render 1. Otherwise compute s_c = sqrt(B_ref/B_c) per context and do Render 2 with that common scalar (pb side only, CPM unchanged). Same seeds and collapse as otafuku. No further iteration; if Render 2 is still outside 1%, report and do not prep.
Render 1 result (lambda=0.78, s=1): B A 0.174413 (ratio 0.9662 to ref), B 0.164883 (0.9657), C 0.168396 (0.9629). Outside the 1% tolerance in all contexts, so Render 2 with s_A=1.01734, s_B=1.01762, s_C=1.01905 (common within context, pb side only).

## 2026-10-06 instruction: pre-submission report for lambda 0.78 (Render 2). Stratified DE sign flips by |LFC| thresholds (diagnostic only), pseudobulk direction comparison base vs candidate excluding all 300 panel genes, complete ledger update, final report as markdown. Submit with user-given model name "開運" and VCC_TOKEN after the report. Stop and report on any new inconsistency; no further model change. MSE<0.930 is provisional; adoption needs PDS, DE and Overall; an MSE-only win that lowers Overall is not promoted.

## 2026-10-07 instruction: 開運 result recorded (HOLD; otafuku base kept). Next single change: per-context pb amplitude so estimated B/claim = 0.95, lambda = 1, k = 100, all other settings as otafuku. Starting m from otafuku measured values: A 1.3857, B 1.5210, C 1.5148 (initial; verify after render). Checks: B/claim <= 1 (B/claim must not exceed 1), diff-space vs otafuku, DE LFC and n_pred changes reported, no DE-invariance guarantee. Adoption needs PDS, DE and Overall, not MSE alone.

## 2026-10-07: 伊賀の天然水 (mctx-b095, Overall 0.148327, raw MSE 0.9268) ADOPTED as new base per user decision (MSE promising + Overall improved + PDS/DE flat-to-better). Next: k=200 variant of the same B/claim≈0.95 rule, base=mctx-b095, lambda=1. Reuse slot A's context A (B/claim 0.9524, m=1.54) and B (0.9505, m=1.595) since already within tolerance of 0.95; rebuild only context C (slot A measured B/claim 0.9722 at m=1.68 -> corrected m=1.6607). Also: light audit of K562 norm vs n_cells (-0.96) -- transform-only dependence, synthetic-bulk sanity check, no new large downloads, sequential heavy jobs.

## Finding (2026-10-07): Slot A's context B render has a broken RNG seed stream
Slot A's final context B is from `slotA_k200_retryB.py` (ONLY_CTX=B), which skips context A's loop
iteration entirely and therefore never consumes the master RNG's 300 draws for context A before
rendering B. A correctly-sequential A->B->C run would render B starting from rng_master's position
AFTER A's 300 draws; the retry started B from rng_master's INITIAL state instead. Evidence: comparing
the k=200-vs-mctx-b095 DE/direction/cell-total check showed context B's per-target total UMI differs
from the base (cell_total_rel_change_max_abs=0.0406, one target off by 128%), while A and C (both
correctly seeded) show exactly 0.0. This means reusing slot A's B as-is would confound the intended
k=100->200 change with an uncontrolled seed difference. Context B is being re-rendered with the
correct seed position (A's 300 draws replayed first) before any gate check or submission.

## 2026-10-08 instruction: とき315号 result recorded, provisional new base; K562 audit report requested; further exploration on hold; recipe doc for 10/15 rehearsal
Verbatim (translated gist, Japanese original in session): (1) confirm the submission/entry/sha256
correspondence to the intended candidate (k=200, lambda=1, per-context B/claim≈0.95 rule) and that
no other setting changed from the comparison base. (2) record とき315号 (Overall 0.1486) as the
provisional new base: save unrounded raw/scaled 6 metrics, build recipe, artefacts, sha256; keep
伊賀の天然水 (0.1483) too. Interpretation: "MSE improved but DE-metric degradation offset most of
the benefit" -- do not attribute the degradation definitively to render noise. (3) hold further
budget/amplitude exploration (no k=400, no fine amplitude tuning) until new evidence. (4) report the
K562 audit results (already run this session, reports/k562_norm_ncells_audit.md): raw bulk X's units
+ evidence, n_cells entry formulas for the pc1e5 (norm) vs pc3e5 (direction) paths, the synthetic-bulk
null-check result, confirmed issues vs undetermined items -- do not introduce a cell-count-based
correction on the correlation alone; the next model change will be chosen from this audit's result.
(5) update the new base's generation/reproduction procedure ahead of the 10/15 rehearsal.

Actions taken: (1) confirmed entry PkiARQlHT5NWSSLT6x4k's sha256 matches pred_mctx_b095_k200.vcc,
and that only k=100->200 + the 3 re-derived per-context m values changed vs mctx-b095 (recorded in
self_best_checksums.md). (2) fetched unrounded status (score_avg 0.14863153463695933), recorded raw/
scaled 6-metric diffs vs 伊賀の天然水 in self_best_checksums.md, marked とき315号 PROVISIONAL NEW
BASE, both artefact sets retained, interpretation recorded exactly as instructed (no cause attributed
to render noise). (3) recorded the hold on k=400/fine-tuning explicitly in the ledger entry. (4) K562
audit was already complete (reports/k562_norm_ncells_audit.md, written 2026-10-07); summarised back to
the user in this turn, no new correction introduced. (5) wrote docs/current_base_recipe.md: full
reproducible step chain (doctorpepper->otafuku->伊賀の天然水->とき315号), prerequisites, exact
scripts/parameters/seeds per step, vcc prep/submit commands, and the RNG-seed-replay rule as a
mandatory procedure for any future partial-context-reuse build.

## 2026-10-13 instruction (VIP R environment + filtered-object audit, sections A–J): CD4 stays closed_rejected (no derivative, sweep or gap-fill). R environment approved (prefer user-local conda/micromamba; else apt r-base-core r-base-dev --no-install-recommends if candidate >= 4.1; no external repo, no dist-upgrade, no system-wide Seurat, no swap / Python env changes; packages in /home/user/vcc_exp/.r-lib, Matrix + SeuratObject only). Download ONLY genome_wide_filtered.rds (MD5 ac52c41233fc7a5a5c3810e0a075007f; one retry on mismatch, then stop); never binA/B/C. Hard memory cap before readRDS (systemd-run MemoryMax=20G MemorySwapMax=0, or verified prlimit); gate peak RSS <=16 GiB GREEN, 16–18 YELLOW, >18 / OOM / swap = FAIL. Then smoke audit, extraction and Replogle diagnostics only after gates pass. Still forbidden: VIP weight, Replogle averaging, K562 replacement, gap-fill, 4th vote, D rebuild, render, prep, submit.

## 2026-10-14 instruction: A–C judged PASS. Only the D1 load-only test (new scripts/vip_rds_load_only.R: readRDS + class/version/assays/layers/cells/genes/meta columns/counts class+dim; no value scan, no tallies, no str/summary) and, only if D1 passes (exit 0, oom 0, oom_kill 0, swap.peak 0, max RSS <= 18 GiB, counts layer found and sparse), the D2 smoke audit (scripts/vip_rds_smoke.R, separate new scope; chunked value checks, integer-like = max|x-round(x)| <= 1e-8 with measured max saved; true NTC not decided by string search alone, all candidates + manifest relation; VCC mapping split exact / Ensembl unique / alias candidate / unmapped / ambiguous, no manual alias applied). Pre-run: record R / Matrix / SeuratObject / .libPaths, MD5 + SHA-256 (mismatch -> do not run), no heavy process, systemd scope MemoryMax=20G MemorySwapMax=0. FAIL -> no cap increase, no retry, no D2. Outputs via .tmp + completion sentinel + JSON parse + required fields + atomic rename. Still forbidden: vip_filtered_extract.R pseudobulk, bins, Replogle comparison, D matrix, VIP integration, render, prep, submit. Report items 1–20.

## 2026-10-14 instruction (VIP bridge): D1 FAIL final; D2 not run. vip_r_readrds_analysis_path = closed_failed_memory; vip_k562_family_bulk = blocked_pending_bridge_export (not closed_rejected); vip_biological_candidate = not_evaluated. Python RDS parser NOT approved (pyreadr no S4/list; rdata/rds2py build the whole tree; no shown memory advantage; parser verification risk). Approved: one-shot R bridge export of raw sparse slots + metadata (slot access only; no LayerData/Layers/Cells/obj[[ ]]/colSums/value scans), MemoryMax=22G, MemorySwapMax=0, one real run only, synthetic SeuratObject v5 test first (any FAIL -> real RDS not read), tmp dir -> atomic rename, post-export audit in Python on memmaps. Bridge FAIL at 22G -> blocked_local_memory; no 23-25G, no swap, no custom parser, no bin attempt, no retry of the filtered object; next: same exporter once on a >= 64 GiB machine/HPC, else closed_inaccessible, focus on toki315 safe model and the D/E/F preflight. Still forbidden after a PASS: pseudobulk, guide merge, Replogle, split-half, consensus, gap-fill, D, render, prep, submit, bins.

## 2026-10-14 instruction (VIP bridge exception retry B): run 1 stays an official FAIL (records, guard, exit 137, oom 1, oom_kill 1, 21.964 GiB, i.bin 17.7 %, synthetic 6/6 unchanged). New fields vip_bridge_run_1 = failed_oom_exporter_chunk_retention_bug, exception_retry_approved true, limit 1, status blocked_pending_exception_retry. Delete run 1 partial tmp after inventory + summary (realpath checked; guard/logs/reports kept; stop if a final dir exists). Fix only the exporter chunk loop (rm chunk + gc after each writeBin, gc after each vector); no change to chunk size, dtype, endianness, index base, matrix selection, mapping, metadata format, input, packages, cap, swap, post-export validation; any other change needed -> report without reading the real RDS. Approval file bridge_exception_approval_20261014.yaml (hashes, run limit 1, atomic consumption; launcher must not ignore guards). Re-run synthetic 6/6 + multi-chunk stress (>= 100 chunks, RSS first10 vs last10 median <= 256 MiB, no monotone rise, no leftover chunk object). Run 2 only if both PASS: 22G, swap 0, new scope / run ID / tmp, periodic progress lines; PASS needs exit 0, no signal, oom 0, oom_kill 0, swap 0, cgroup peak < 22 GiB, BRIDGE_COMPLETE, manifests, atomic rename, full CSC audit, nCount / nFeature all cells, no duplicates -> bridge_exported_pending_audit_review. FAIL -> blocked_local_memory, local attempts exhausted; no 3rd attempt, no cap/swap/chunk change, no parser, no bins.

## 2026-10-14 instruction (VIP run 2, option b adopted): MemoryHigh=21G / MemoryMax=22G / MemorySwapMax=0 on the run 2 scope only (no unconditional MemoryHigh elsewhere); exporter = current gc-fixed version, real chunk size unchanged; this is the last local real-RDS run. Verify memory.high/max/swap.max right after start, stop before reading the RDS on mismatch. Approval: new launcher hash, memory_high/max/swap fields, required list (exit 0, no signal, oom 0, oom_kill 0, swap 0, BRIDGE_COMPLETE, atomic rename, CSC audit, nCount/nFeature all cells, metadata cell order); high events allowed (count recorded); max events -> yellow, not corruption by itself; memory.peak record-only. Re-run synthetic 6/6 (byte-identical, oom/kill/swap 0) and large-heap stress with MemoryHigh (no RSS growth, exact, oom/kill/swap 0, max=0 desirable, record current/peak/anon/file/file_dirty/file_writeback/kernel/RSS/events). Then consume approval and run. GREEN: all PASS + max events 0 + max RSS <= 21.0 GiB; YELLOW: all PASS but max events > 0 / RSS > 21 / peak near 22 / many high events (bridge usable, no further local RDS runs); FAIL: oom/kill/swap/signal/exit/incomplete/audit mismatch/no rename -> blocked_local_memory, attempts exhausted. After PASS only the post-export audit; no pseudobulk, guide merge, Replogle, split-half, consensus, gap-fill, bins, D, render, prep, submit.

## 2026-10-14 instruction (VIP pseudobulk design): run 2 GREEN_PASS accepted; bridge usable; original RDS never readRDS-ed locally again; audit re-run accepted. Status bridge_exported_pending_pseudobulk_design. Bridge read-only with full hash re-check before use. New scripts vip_pseudobulk_design.py (metadata + p.bin/dim.bin only) and vip_pseudobulk_synthetic_test.py. Preflight expected values (326247 / 48 / 7949 / 66 / 124 / 118 / 79), coverage tables, Replogle shared targets, K562-uncovered 29 in VIP. Scope: 124 VCC exact targets + NO-TARGET; no CTRL, alias labels, non-VCC, bins, light export. Feature axis to official 18533 (exact / unique Ensembl / unique alias / unmapped / ambiguous / many-to-one; yield >= 95 %, mask, no zero-fill, many-to-one summed at raw stage). Primary: pooled target raw counts, per-sample NO-TARGET CPM, UMI-weighted matched control, existing gwps pseudobulk transform pc 3e5 (no new logFC). Sample-control gate (NTC in every target sample, >= 20 per sample, < 5 % of target cells in low-NTC samples). Guide-balanced secondary (>= 5 cells, >= 2 guides). Split-half with five seeds (hash order alternating within (gene, guide, sample) / (NTC guide, sample), n >= 40, halves >= 15). Replogle comparison gates pre-registered. I/O / memory estimate (RAM <= 4 GiB, temp <= 5 GiB). Synthetic unit tests. Stop on any listed condition. No real x/i aggregation, Replogle comparison, consensus, gap-fill, D, render, prep, submit.

## 2026-10-14 instruction (VIP gate decisions + real run): feature gate judged by round_half_up(exact, 3) >= 0.950 (exact 0.9498112020, rounded 0.950 -> PASS; never described as exact >= 0.95); auxiliary internal-axis coverage 18097/18102 = 0.9997; no HGNC alias table; unmapped/ambiguous unused; unmeasured masked. Split-half: continuous alternation (5 distinct assignment hashes, overlap 0, union full, per-target and per-sample NTC half counts, eligible list + exclusion reasons, no shared NTC). Comparator Replogle K562 GWPS; Essential unused; pre-registered metrics and thresholds unchanged. If synthetic tests pass: real aggregation, count conservation audit, target-pooled and guide-balanced responses, five-seed split-half, GWPS comparison, 1000 label permutations. Still forbidden: consensus, blend weights, 10-target gap-fill, D, render, prep, submit.

## 2026-10-14 instruction (VIP final): final status closed_rejected_reproducibility. FAIL strengths recorded: top-100 sign 0.530 = preregistered FAIL / borderline_insufficient (not a rejection reason alone); split-half 0.011 = hard FAIL, decisive source-reliability veto; VIP-GWPS centered cos 0.016 = hard FAIL, transferability veto; strong-quartile 0.017 = hard FAIL, most important veto; retrieval PASS = sparse target-specific signal, not grounds for whole-transcriptome integration. Decision by hard vetoes on directional reproducibility, not by gate count; split-half not changed to PASS. No VIP blend, gap-fill, top-gene-only, strong-target-only or weight sweep. Move to toki315 production-safe and the D/E/F preflight.
