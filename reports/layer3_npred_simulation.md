# Layer 3 n_pred: direct simulation, validated against real Jurkat/RPE-1 DE

n_cells=400, depth=20000.0, gate CPM>=5.0, no tie correction (conservative).

## Validation: simulated vs actually-observed real n_real

**Jurkat**: correlation=0.903, sum(sim)/sum(real)=0.552

       real_n_real   sim_n_real
count   184.000000   184.000000
mean    666.858696   368.130435
std    1042.878604   530.221734
min       0.000000     0.000000
25%      13.500000    19.750000
50%     160.500000   134.500000
75%     823.500000   510.000000
max    4911.000000  2945.000000

**RPE-1**: correlation=0.976, sum(sim)/sum(real)=0.627

       real_n_real   sim_n_real
count   185.000000   185.000000
mean    716.870270   449.275676
std    1220.363401   782.663669
min       0.000000     0.000000
25%      13.000000    24.000000
50%      98.000000   112.000000
75%     889.000000   462.000000
max    5330.000000  3814.000000

## n_pred distribution across the 300 official targets (Jurkat/context-A recipient)

count    300.000000
mean       0.003333
std        0.057735
min        0.000000
25%        0.000000
50%        0.000000
75%        0.000000
max        1.000000

**n_pred < 10 (effectively no response): 300/300** (spec-implied expectation: 39-91/300)

(-0.001, 10.0]        300
(10.0, 50.0]            0
(50.0, 100.0]           0
(100.0, 500.0]          0
(500.0, 1000.0]         0
(1000.0, 100000.0]      0
