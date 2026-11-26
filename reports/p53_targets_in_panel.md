# p53-dependent response among the 300 official VCC2026 targets

300/300 official targets had usable orion HCT116 and/or HEK293T pseudobulk (pass/fail kd_quality) to compute a p53-module score. Gate is continuous (`p53_dependency` column, [0,1]), not binary -- HEK293T shows partial residual p53 activity (Task 1: +0.06 to +0.90 on RPL/RPS knockdown), so it is never treated as a clean zero.

**20/300 targets show a p53-dependent response** (illustrative screen: HCT116 p53-module mean log2fc > 0.2 AND p53_dependency > 0.5). This count sets the ceiling on how much p53 gating can matter for this submission -- if it were 0, gating would have nothing to act on; if it's a sizeable fraction, gating is worth the implementation cost.

## Top 20 by HCT116 p53-module induction

                  symbol  hct116_p53_lfc  hek293t_p53_lfc  p53_dependency
ENSG00000146414    SHPRH        0.768787         0.028156        0.963376
ENSG00000277462   ZNF670        0.543599         0.163354        0.699495
ENSG00000174574  AKIRIN1        0.361694        -0.096422        1.000000
ENSG00000127948      POR        0.347648         0.043820        0.873954
ENSG00000157379    DHRS1        0.326225         0.140433        0.569522
ENSG00000183010    PYCR1        0.297561        -0.200185        1.000000
ENSG00000166557    TMED3        0.288930        -0.074645        1.000000
ENSG00000088247    KHSRP        0.284931         0.104245        0.634138
ENSG00000155592  ZKSCAN2        0.280950         0.087283        0.689328
ENSG00000205250     E2F4        0.270445         0.005246        0.980603
ENSG00000179922   ZNF784        0.253476         0.062707        0.752613
ENSG00000171100     MTM1        0.230525        -0.068110        1.000000
ENSG00000047579   DTNBP1        0.226667         0.022293        0.901647
ENSG00000101412     E2F1        0.223353         0.041091        0.816027
ENSG00000143393    PI4KB        0.219589        -0.010101        1.000000
ENSG00000106261  ZKSCAN1        0.217074        -0.027365        1.000000
ENSG00000178229   ZNF543        0.212853        -0.185029        1.000000
ENSG00000072062   PRKACA        0.212836        -0.045522        1.000000
ENSG00000113716   HMGXB3        0.209974         0.006940        0.966951
ENSG00000148143   ZNF462        0.206130         0.013709        0.933495

## Watch categories: do known stress-response classes rank highly?

### spliceosome: none of these genes are among the 300 official targets

### proteasome (n=1 in panel)

symbol  hct116_p53_lfc  hek293t_p53_lfc  p53_dependency  rank
 PSMB9        -0.02172        -0.054811             0.0   164
(out of 300 ranked targets)

### DNA replication/repair: none of these genes are among the 300 official targets

### MDM2 itself: none of these genes are among the 300 official targets


Full table (all 300 targets): reports/p53_targets_in_panel_full.csv
