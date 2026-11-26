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

## Mechanism check on the harness DE (Jurkat / RPE1)

No official-300 target is in the harness DE panels, so the 300 overrides can't be checked directly. Instead: for every harness DE target that HAS a promoter-neighbour (same rule), is that neighbour negative in the real DE?

- **Jurkat**: 0 promoter-neighbour pairs had a DE row.
- **RPE1**: 0 promoter-neighbour pairs had a DE row.
