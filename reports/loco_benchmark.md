# LOCO benchmark (2026-10-02)

Baseline: 3 sources (K562, HCT116, HEK293T). KOLF2.1J excluded (0-byte file, download never completed). CD4/H1-as-source follow-on.


## Baseline (3 sources: K562, HCT116, HEK293T)


### held-out=K562 (n_shared=2008)

overall: cos=0.0490 sign_acc=0.5550 frac_top200_in_top500=0.0300


Q1 (n=502): cos=0.0300 sign_acc=0.5050 frac=0.0250

Q2 (n=502): cos=0.0399 sign_acc=0.5250 frac=0.0300

Q3 (n=502): cos=0.0605 sign_acc=0.5950 frac=0.0350

Q4 (n=502): cos=0.1341 sign_acc=0.6850 frac=0.0450


### held-out=HCT116 (n_shared=18289)

overall: cos=0.0155 sign_acc=0.5000 frac_top200_in_top500=0.0300


Q1 (n=4573): cos=0.0109 sign_acc=0.4800 frac=0.0300

Q2 (n=4572): cos=0.0093 sign_acc=0.4950 frac=0.0300

Q3 (n=4572): cos=0.0157 sign_acc=0.5050 frac=0.0300

Q4 (n=4572): cos=0.0506 sign_acc=0.5750 frac=0.0350


### held-out=HEK293T (n_shared=18286)

overall: cos=0.0155 sign_acc=0.5000 frac_top200_in_top500=0.0350


Q1 (n=4572): cos=0.0094 sign_acc=0.4750 frac=0.0400

Q2 (n=4572): cos=0.0127 sign_acc=0.4950 frac=0.0400

Q3 (n=4571): cos=0.0192 sign_acc=0.5150 frac=0.0300

Q4 (n=4571): cos=0.0424 sign_acc=0.5700 frac=0.0250


## +H1 (4 sources)


### held-out=K562 (n_shared=2008)

overall: cos=0.0504 sign_acc=0.5575 frac_top200_in_top500=0.0300


Q1 (n=502): cos=0.0307 sign_acc=0.5050 frac=0.0250

Q2 (n=502): cos=0.0408 sign_acc=0.5250 frac=0.0300

Q3 (n=502): cos=0.0613 sign_acc=0.6000 frac=0.0350

Q4 (n=502): cos=0.1350 sign_acc=0.6900 frac=0.0450


### held-out=HCT116 (n_shared=18289)

overall: cos=0.0157 sign_acc=0.5000 frac_top200_in_top500=0.0300


Q1 (n=4573): cos=0.0109 sign_acc=0.4800 frac=0.0300

Q2 (n=4572): cos=0.0094 sign_acc=0.4950 frac=0.0300

Q3 (n=4572): cos=0.0158 sign_acc=0.5050 frac=0.0300

Q4 (n=4572): cos=0.0509 sign_acc=0.5750 frac=0.0350


### held-out=HEK293T (n_shared=18286)

overall: cos=0.0156 sign_acc=0.5000 frac_top200_in_top500=0.0350


Q1 (n=4572): cos=0.0096 sign_acc=0.4750 frac=0.0400

Q2 (n=4572): cos=0.0128 sign_acc=0.4950 frac=0.0400

Q3 (n=4571): cos=0.0193 sign_acc=0.5150 frac=0.0300

Q4 (n=4571): cos=0.0425 sign_acc=0.5700 frac=0.0250


### held-out=H1 (n_shared=300)

overall: cos=0.0694 sign_acc=0.5250 frac_top200_in_top500=0.0450


Q1 (n=75): cos=0.0587 sign_acc=0.5150 frac=0.0400

Q2 (n=75): cos=0.0678 sign_acc=0.5050 frac=0.0400

Q3 (n=75): cos=0.0753 sign_acc=0.5450 frac=0.0500

Q4 (n=75): cos=0.0796 sign_acc=0.5500 frac=0.0550


## +CD4 (5 sources)


### held-out=K562 (n_shared=2022)

overall: cos=0.0480 sign_acc=0.5700 frac_top200_in_top500=0.0300


Q1 (n=506): cos=0.0265 sign_acc=0.5100 frac=0.0200

Q2 (n=506): cos=0.0393 sign_acc=0.5300 frac=0.0300

Q3 (n=505): cos=0.0599 sign_acc=0.6200 frac=0.0350

Q4 (n=505): cos=0.1292 sign_acc=0.6950 frac=0.0400


### held-out=HCT116 (n_shared=18291)

overall: cos=0.0141 sign_acc=0.5050 frac_top200_in_top500=0.0300


Q1 (n=4573): cos=0.0099 sign_acc=0.4850 frac=0.0300

Q2 (n=4573): cos=0.0088 sign_acc=0.4950 frac=0.0300

Q3 (n=4573): cos=0.0141 sign_acc=0.5050 frac=0.0300

Q4 (n=4572): cos=0.0390 sign_acc=0.5700 frac=0.0350


### held-out=HEK293T (n_shared=18303)

overall: cos=0.0138 sign_acc=0.5000 frac_top200_in_top500=0.0300


Q1 (n=4576): cos=0.0089 sign_acc=0.4850 frac=0.0350

Q2 (n=4576): cos=0.0112 sign_acc=0.4950 frac=0.0350

Q3 (n=4576): cos=0.0166 sign_acc=0.5100 frac=0.0300

Q4 (n=4575): cos=0.0339 sign_acc=0.5500 frac=0.0250


### held-out=H1 (n_shared=300)

overall: cos=0.0755 sign_acc=0.5475 frac_top200_in_top500=0.0525


Q1 (n=75): cos=0.0661 sign_acc=0.5350 frac=0.0400

Q2 (n=75): cos=0.0734 sign_acc=0.5150 frac=0.0500

Q3 (n=75): cos=0.0777 sign_acc=0.5650 frac=0.0650

Q4 (n=75): cos=0.0851 sign_acc=0.5900 frac=0.0600


### held-out=CD4 (n_shared=11083)

overall: cos=0.0077 sign_acc=0.5050 frac_top200_in_top500=0.0350


Q1 (n=2771): cos=0.0057 sign_acc=0.5000 frac=0.0350

Q2 (n=2771): cos=0.0062 sign_acc=0.5050 frac=0.0350

Q3 (n=2771): cos=0.0074 sign_acc=0.5050 frac=0.0350

Q4 (n=2770): cos=0.0128 sign_acc=0.5150 frac=0.0350
