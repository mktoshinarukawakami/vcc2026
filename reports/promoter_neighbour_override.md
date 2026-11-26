# Promoter-neighbour override -- coverage + verification

Ensembl 110 GTF. TSS-aware rule: |TSS(neighbour) - TSS(target)| <= 1000bp -> lfc -2.0; <= 2000bp -> lfc -1.0. Own-gene excluded.


## Pair count -- TSS-aware (strand from GTF)

- **66 (target, gene) pairs** across 66 targets  (53 in the <=1kb band [lfc -2.0], 13 in the 1-2kb ring [lfc -1.0])
- distance: min 5, median 302, max 1970
- example pairs:

  - NAIF1 -> SLC25A25  chr9 d=5bp  lfc -2.0 (strands -/+)
  - PRMT7 -> SLC7A6OS  chr16 d=5bp  lfc -2.0 (strands +/-)
  - PPIP5K2 -> GIN1  chr5 d=11bp  lfc -2.0 (strands +/-)
  - DNTTIP1 -> WFDC3  chr20 d=22bp  lfc -2.0 (strands +/-)
  - KDM5A -> CCDC77  chr12 d=47bp  lfc -2.0 (strands -/+)
  - SLIRP -> ALKBH1  chr14 d=48bp  lfc -2.0 (strands +/-)
  - TRIP4 -> PCLAF  chr15 d=61bp  lfc -2.0 (strands +/-)
  - NUP37 -> PARPBP  chr12 d=63bp  lfc -2.0 (strands -/+)
  - ANKZF1 -> ATG9A  chr2 d=66bp  lfc -2.0 (strands +/-)
  - MED15 -> KLHL22  chr22 d=69bp  lfc -2.0 (strands +/-)
  - WBP4 -> ELF1  chr13 d=69bp  lfc -2.0 (strands +/-)
  - DHRS1 -> NOP9  chr14 d=70bp  lfc -2.0 (strands -/+)

## Pair count -- strand-free (min gene-boundary dist)

- **173 (target, gene) pairs** across 135 targets  (122 in the <=1kb band [lfc -2.0], 51 in the 1-2kb ring [lfc -1.0])
- distance: min 5, median 512, max 1997
- example pairs:

  - PRMT7 -> SLC7A6OS  chr16 d=5bp  lfc -2.0 (strands +/-)
  - NAIF1 -> SLC25A25  chr9 d=5bp  lfc -2.0 (strands -/+)
  - DEK -> KDM1B  chr6 d=6bp  lfc -2.0 (strands -/+)
  - PPIP5K2 -> GIN1  chr5 d=11bp  lfc -2.0 (strands +/-)
  - DNTTIP1 -> WFDC3  chr20 d=22bp  lfc -2.0 (strands +/-)
  - POR -> TMEM120A  chr7 d=24bp  lfc -2.0 (strands +/-)
  - TRPC4AP -> MYH7B  chr20 d=33bp  lfc -2.0 (strands -/+)
  - ANKRD52 -> SLC39A5  chr12 d=39bp  lfc -2.0 (strands -/+)
  - RABEP2 -> ATP2A1  chr16 d=45bp  lfc -2.0 (strands -/+)
  - PKN3 -> ZDHHC12  chr9 d=46bp  lfc -2.0 (strands +/-)
  - ZDHHC12 -> PKN3  chr9 d=46bp  lfc -2.0 (strands -/+)
  - KDM5A -> CCDC77  chr12 d=47bp  lfc -2.0 (strands -/+)

## Current delta on these pairs (pc=1e5 post-vote D)

- current delta: <0 for 52/66, ==0 for 11, >0 for 3
- of the pairs the override sets to -2.0/-1.0, the ones currently >=0 are the sign-flip wins: **14 pairs**
- current delta stats: min -1.982, median -0.427, max 0.065

## Mechanism check on the harness DE (Jurkat / RPE1)  -- CONFIRMED

No official-300 target is in the harness DE panels, so the 300 overrides can't
be checked directly. Instead: for every harness DE target that HAS a
promoter-neighbour by the same TSS rule, is that neighbour negative in the real
`de.parquet`, vs a random-panel-gene baseline for the same target?

(de.parquet `target` is mixed symbol/Ensembl -- handled: ENSG* used directly,
else sym2ens.)

| line | pairs with a DE row | neighbour log2fc median | frac < 0 | frac(sig & < 0) | random baseline median |
|---|---|---|---|---|---|
| Jurkat | 39 (48 targets have a neighbour) | **-1.385** | 87% | 67% | -0.002 |
| RPE1   | 28 (44 targets)                | **-1.411** | 96% | 71% | -0.013 |

**Δmedian ≈ -1.4 vs random on both lines.** The mechanism is real and large:
genes whose TSS sits within ~2kb of a knocked-down gene's TSS are co-repressed
by a median ~-1.4 log2fc (~90% negative, ~70% BH-significant). This is exactly
dCas9-KRAB spreading to shared / bidirectional / tandem promoters. Not uniform
(a few pairs are ~0 -- annotation TSS off, or the neighbour's real promoter is
elsewhere), but the aggregate is overwhelming.

## Verdict

- Mechanism: **confirmed** (real median ~-1.4, ~90% negative).
- 300-panel coverage: **66 (target, gene) pairs** (53 at the -2 band, 13 at
  -1), all opposite-strand = bidirectional promoters. Memo said ~35; we get 2x
  (likely a slightly looser window / no expression filter -- still 66 of
  300x18533).
- Our pipeline is already mostly right here: **52/66 pairs already negative**
  (reference sources capture co-repression naturally), median current delta
  -0.43. The override's marginal value: **14 pairs currently >= 0** (11 zero,
  3 wrong sign) get fixed, and the 52 weak-negatives get reinforced toward the
  real ~-1.4.
- Magnitude caveat: our pipeline clips |lfc| to the ~0.49 NTC-guide bound, so a
  post-vote override of -2/-1 lands at ~-0.49 after the clip -- correctly
  signed but still understating the real ~-1.4. A post-clip override (bypassing
  the bound for these 66 verified coords) preserves magnitude; test both on the
  harness.

Next: `scripts/promoter_override_sweep.py` -- apply the same rule to the
HARNESS targets (which DO have ~45 neighbour pairs each, verified real ~-1.4),
override + render + pdex-score, 3 seeds x {Jurkat, RPE1}. If avg_score improves
there, adopt for the 300.
