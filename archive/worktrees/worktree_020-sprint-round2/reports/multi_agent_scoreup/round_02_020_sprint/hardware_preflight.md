# Hardware preflight

2026-10-18 JST。GPU/host process の可視性はsandboxに限定される。ユーザーは重い処理が動いていないと明示した。

- `/proc` RAM available: 22.79 GiB、total: 25.44 GiB、swap free: 48.00 GiB。
- filesystem free: 439.45 GiB。
- NVIDIA tooling/deviceを観測できず、GPU model/VRAM/CUDA実行可否はUNVERIFIED。旧報告はIntel integrated/no CUDA。
- 既存STATE CPU environment/synthetic smokeは読み取り専用。研究用 `.venv` は既存パッケージのコピーで作成、network/package installなし。
- full STATE trainingは実行しない。cloud/HPC allocationはUNKNOWN、軽量候補はCPUを前提に審査する。
