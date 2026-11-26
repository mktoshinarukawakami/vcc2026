# Split-vote genes and co-expression fill (harness)

combine_vote drops win==0 genes to exactly 0. This measures the real-significant SPLIT pairs a co-expression fill would add, and its sign accuracy on them.

## Verdict (2026-09-08)

**The split-vote (win==0) co-expression fill as proposed does NOT work.**

1. **SPLIT is tiny and shrinkage-invariant.** It is 4.6% (Jurkat) / 7.4%
   (RPE1) of real-significant pairs, ~550-620 genes/target, and **identical
   at pc=0 and pc=1e5** (+-2 pairs) -- shrinkage scales delta toward 0 but
   does not flip signs, so the vote structure is fixed.
2. **Co-expression on SPLIT genes is at/below chance.** Jurkat 0.565,
   **RPE1 0.471 (below 0.5 -- filling would actively hurt RPE1).**
   Yield (2a-1)*cov: Jurkat +0.006, RPE1 **-0.004**.
3. The bigger class is **`partial`** (2-vs-1 vote, ~52% of real-sig). There
   the vote-sign is weak (0.596 / 0.583) and co-expression is comparable or
   better *for Jurkat* (0.674) but *worse for RPE1* (0.563). Same asymmetry.

**Root cause is the Task-2 asymmetry, not the class definition:**
co-expression is a usable signal for Jurkat (far from Orion, d_var2k=0.878)
and a losing one for RPE1 (near Orion, d_var2k=0.608). Any co-expression
blend -- split-fill, partial-override, or the full weighted vote -- gains on
A-like contexts and loses on B-like ones.

**The only viable form is distance-gated:** apply the co-expression
signal only where `1 - pearson_r` on the top-2000 variable genes (recipient
NTC vs Orion NTC) is high. Production: context A (Jurkat) yes, context B
(RPE1) no, context C by measurement. See
`reports/task2_coexpr_coverage_summary.md` section 3.

FID note: FID = k / max(n_pred, n_conf) is coverage-capped, and shrinkage cut
n_pred (~1000 -> ~540). A co-expression fill adds coverage (nonzero delta on
currently-zeroed genes) -- but only helps FID if the added signs beat chance,
which for RPE1 they do not.



## pseudo_count = 0

### Jurkat  (122571 real-sig pairs; 166 covered targets)

- all-gene class mix (mean/target): full 30.8%  partial 60.5%  **SPLIT 6.77%**  null 1.9%  | SPLIT genes/target = 550
| class | n real-sig | % of real-sig | vote-sign acc | coexpr-fill acc | coexpr yield (2a-1)*cov |
|---|---|---|---|---|---|
| full | 46048 | 37.6% | 0.753 | **0.695** | 0.1462 |
| partial | 64215 | 52.4% | 0.596 | **0.674** | 0.1819 |
| SPLIT | 5649 | 4.6% | nan | **0.565** | 0.0060 |

### RPE1  (132497 real-sig pairs; 170 covered targets)

- all-gene class mix (mean/target): full 31.1%  partial 58.4%  **SPLIT 7.67%**  null 2.8%  | SPLIT genes/target = 622
| class | n real-sig | % of real-sig | vote-sign acc | coexpr-fill acc | coexpr yield (2a-1)*cov |
|---|---|---|---|---|---|
| full | 43903 | 33.1% | 0.725 | **0.574** | 0.0491 |
| partial | 68281 | 51.5% | 0.583 | **0.563** | 0.0652 |
| SPLIT | 9772 | 7.4% | nan | **0.471** | -0.0043 |


## pseudo_count = 100000

### Jurkat  (122571 real-sig pairs; 166 covered targets)

- all-gene class mix (mean/target): full 30.8%  partial 60.5%  **SPLIT 6.77%**  null 1.9%  | SPLIT genes/target = 550
| class | n real-sig | % of real-sig | vote-sign acc | coexpr-fill acc | coexpr yield (2a-1)*cov |
|---|---|---|---|---|---|
| full | 46050 | 37.6% | 0.753 | **0.695** | 0.1464 |
| partial | 64213 | 52.4% | 0.596 | **0.673** | 0.1817 |
| SPLIT | 5649 | 4.6% | nan | **0.565** | 0.0060 |

### RPE1  (132497 real-sig pairs; 170 covered targets)

- all-gene class mix (mean/target): full 31.1%  partial 58.4%  **SPLIT 7.67%**  null 2.8%  | SPLIT genes/target = 622
| class | n real-sig | % of real-sig | vote-sign acc | coexpr-fill acc | coexpr yield (2a-1)*cov |
|---|---|---|---|---|---|
| full | 43909 | 33.1% | 0.725 | **0.574** | 0.0492 |
| partial | 68275 | 51.5% | 0.583 | **0.563** | 0.0651 |
| SPLIT | 9772 | 7.4% | nan | **0.471** | -0.0043 |
