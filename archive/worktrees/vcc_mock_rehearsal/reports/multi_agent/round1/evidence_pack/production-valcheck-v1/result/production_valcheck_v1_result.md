# production-valcheck-v1 — validation leaderboard result

- entry `hJ6rKdMfhVja1qIBo3zH` · model message `production-valcheck-v1: uniform cap + calibrated m + stable seeds` · submitted 2026-10-16T07:49:45+00:00 UTC / 2026-10-16T16:49:45+09:00
- status published · partition val · panel vcc2026-val-1 · anchors vcc2026-valA-r4+vcc2026-valB-r4+vcc2026-valC-r4 · rank 503
- .vcc `fd75b979074719ecd2fe75a3483a5e1cb1026823696df2aa75ae812e2f59195c` · mock prediction `e5dbf21fc0c4f2df587f14d7d3d8b27821205d2e67bceb6d621599d2a3cdfe72` · validation copy `14fd66691beb9690cbc4a488edea689bb7ef03f27407138c4b35995cdd0303c7` · resolved spec `b99746de6238a81ffaf0a19784ebd7c55f46bd13136309c384ef76dcef757141`
- team Toshi (Fw2nY4ZmIxMozDnzFKPC) · vcc 0.2.0 · plan sha256 `633e07af51db2f3cef5347120929480553fecebf45c3c154fecb0f4cf2bf3428` (fixed before the result)

**decision: self_best** (flags {'strong_pass': False, 'self_best': True, 'production_sanity_pass': True, 'hard_fail': False})

| metric | value | plan range | in range | vs toki315 | vs キムライプ |
|---|---|---|---|---|---|
| overall | 0.149434 | [0.146, 0.151] | True | +0.000803 | +0.000730 |
| pds | 0.818242 | [0.814, 0.821] | True | +0.000271 | +0.000591 |
| mse | 0.919140 | [0.914, 0.929] | True | +0.000041 | -0.003110 |
| nmae | 0.953395 | [0.95, 0.957] | True | -0.000047 | +0.000467 |
| fid | 0.504858 | [0.499, 0.508] | True | +0.000268 | +0.000150 |
| reach | 0.136674 | [0.116, 0.152] | True | +0.002774 | +0.000113 |
| jac | 0.030873 | [0.029, 0.032] | True | +0.000012 | -0.000019 |

Not a single-variable ablation: no individual change is credited or blamed for any metric difference.
No second submission without a new human decision.
