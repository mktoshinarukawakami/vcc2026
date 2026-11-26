# Reviewable research guards

実データはmetadata-only STOP。合成test PASSはモデル性能やproduction統合の許可ではない。

既存research `.venv` を使い、Round2 report directoryをworking directoryにする:

```
PYTHONDONTWRITEBYTECODE=1 PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 /home/user/vcc/worktrees/020-sprint-round2/.venv/bin/python -m implementation.run_checks --out implementation_checks/synthetic_tests_attempt_01
```

Current metadata CLI（root pinned integrity receiptを別途明示する）:

```
PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 /home/user/vcc/worktrees/020-sprint-round2/.venv/bin/python -m implementation.preflight --registry inherited/A3_data/source_registry.yaml --genes /home/user/vcc/data/external/vcc_2026_controls/gene_names.csv --integrity prepared_PB_hash_identity.json --a3-dir agents/A3_evidence --h1-license-review cross_review/A3_reviews_A4.md --no-full-hash --out implementation_checks/real_metadata_preflight
```

Exit2とBLOCKED/STOPは期待動作。Outputはadmissibility、BLOCKED draft JSON/TSV、STOP receiptだけ。既存artifactを上書きしない。必要proofが揃ってもこのprototypeはreal fit APIを提供しない。入力receipt・metadata・code/protocolのbindingをreviewする。

`metrics.py` は immutable inherited A4 metricsを独立コピーしたもの。Production/Safe importやsource/config editはない。Primary proxy、追加diagnostics、per-gate vs joint proposal、reference fidelityは [PROTOCOL.md](PROTOCOL.md) に固定した。初回/cross-review reportsは変更していない。
