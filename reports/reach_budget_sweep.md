# REACH call-budget sweep (2026-09-16)

Tests cutting each target's called-gene set to a budget fraction (1/2, 1/3,
1/4) before feeding D into the dual-moment IPF emitter, ranked by magnitude
or cross-source agreement (promoter-neighbour genes always force-kept),
on top of current self-best ("nikujaga"). Goal: keep FID raw >= 0.49
(currently 0.504) while recovering REACH raw from 0.131 toward >= 0.17.
1 seed x 2 lines, 6 configs + off baseline each.

## Result: goal not achieved -- FID always drops, REACH only partially recovers, and only on RPE1

| line | config | Δavg | Δpds | Δnmae | Δfid | Δreach | Δjac | sign_acc |
|---|---|---|---|---|---|---|---|---|
| Jurkat | magn_f0.5 | -0.0067 | +0.0076 | -0.0105 | -0.0076 | **-0.0119** | -0.0037 | 0.528(+.021) |
| Jurkat | magn_f0.3333 | -0.0168 | +0.0039 | -0.0281 | -0.0215 | **-0.0154** | -0.0086 | 0.554(+.047) |
| Jurkat | magn_f0.25 | -0.0278 | +0.0018 | -0.0399 | -0.0382 | **-0.0298** | -0.0116 | 0.562(+.055) |
| Jurkat | agre_f0.5 | -0.0051 | +0.0302 | -0.0115 | -0.0105 | **-0.0153** | -0.0048 | 0.534(+.028) |
| Jurkat | agre_f0.3333 | -0.0177 | +0.0368 | -0.0226 | -0.0371 | **-0.0286** | -0.0099 | 0.572(+.065) |
| Jurkat | agre_f0.25 | -0.0309 | +0.0309 | -0.0400 | -0.0635 | **-0.0328** | -0.0139 | 0.586(+.080) |
| RPE1 | magn_f0.5 | -0.0047 | -0.0058 | -0.0047 | -0.0041 | **-0.0026** | -0.0027 | 0.539(+.009) |
| RPE1 | magn_f0.3333 | -0.0091 | -0.0195 | -0.0101 | -0.0087 | **+0.0054** | -0.0065 | 0.547(+.018) |
| RPE1 | magn_f0.25 | -0.0183 | -0.0359 | -0.0161 | -0.0216 | **+0.0016** | -0.0086 | 0.549(+.019) |
| RPE1 | agre_f0.5 | -0.0018 | +0.0139 | -0.0037 | -0.0062 | **-0.0018** | -0.0029 | 0.541(+.011) |
| RPE1 | agre_f0.3333 | -0.0086 | -0.0162 | -0.0099 | -0.0179 | **+0.0180** | -0.0067 | 0.547(+.017) |
| RPE1 | agre_f0.25 | -0.0156 | -0.0254 | -0.0158 | -0.0331 | **+0.0232** | -0.0095 | 0.547(+.018) |

## Findings

1. **On Jurkat, REACH gets worse in every single config** (6/6, -0.012 to
   -0.033), monotonically with budget cut size, for both criteria. Never
   recovers -- the opposite of the goal.
2. **On RPE1, REACH shows a real, growing recovery at the two more
   aggressive cuts** (both criteria): magnitude f0.3333/f0.25 and
   agreement f0.3333/f0.25 are all net-positive, peaking at **agre_f0.25:
   +0.0232** (0.0951 -> 0.1183) -- the single largest REACH movement in
   the whole sweep. Only the gentlest cut (f0.5, either criterion) stays
   negative on RPE1.
3. **FID gets WORSE in literally every one of the 12 configs, on both
   lines**, growing with cut size (worst: Jurkat agre_f0.25 -0.0635, RPE1
   agre_f0.25 -0.0331). This directly conflicts with the other half of the
   user's stated goal (FID raw >= 0.49) -- cutting the call budget trades
   FID away, it doesn't preserve it.
4. **NMAE gets worse in every config on both lines too** (never crosses
   zero) -- consistent with the standing decision rule's rejection
   criterion.
5. Sign-accuracy among the surviving calls climbs substantially and
   monotonically with cut aggressiveness on both lines (up to +0.08 on
   Jurkat at agre_f0.25) -- the selection criteria ARE working as intended
   at picking out more reliable calls. The agreement criterion gives
   noticeably larger PDS gains than magnitude (Jurkat +0.031 to +0.037 vs
   +0.002 to +0.008) but this doesn't translate into a REACH win on Jurkat.

## Verdict

**Does not achieve either stated goal simultaneously.** No config keeps
FID flat/positive while growing REACH -- FID is traded away everywhere,
and the REACH recovery that does happen is real but partial (never reaches
even Jurkat's own un-budgeted 0.1803, let alone the 0.17 target on the
line that actually needed it) and entirely absent on Jurkat. Best single
config by REACH alone is RPE1 agre_f0.25, but its FID cost (-0.033) and
NMAE cost (-0.016) are real, and Jurkat gets nothing but downside from the
same config.

Another cross-line asymmetry (matching the SVD-deflation result earlier
this session) -- worth flagging as a pattern: this pipeline's Jurkat and
RPE1 predictions may be responding to budget/rank-based interventions in
structurally different ways, possibly worth its own investigation rather
than continuing to tune this specific knob.
