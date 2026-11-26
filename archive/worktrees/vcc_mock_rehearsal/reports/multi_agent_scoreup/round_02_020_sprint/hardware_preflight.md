# Hardware / environment preflight (0.2 sprint, round 02)

recorded 2026-10-17T11:30:44+09:00

- **nvidia_smi**: not found (command absent)
- **cuda**: none (no NVIDIA driver/libcuda in /usr/lib/wsl/lib)
- **gpu_model**: Intel(R) Graphics (integrated, Core Ultra 7 366H), Windows driver 32.0.101.8826, AdapterRAM 2 GiB (shared)
- **gpu_memory_for_cuda_gib**: 0
- **wsl_gpu_passthrough**: /dev/dxg present; /usr/lib/wsl/lib has only libd3d12/libd3d12core/libdxcore (DirectX); no CUDA, no Level Zero / oneAPI runtime
- **cpu**: Intel(R) Core(TM) Ultra 7 366H
- **cpu_cores**: 16
- **ram_mib**: {'MemTotal': 26047, 'MemAvailable': 23669, 'SwapTotal': 49152, 'SwapFree': 49152}
- **free_disk_root_gib**: 467
- **data_dir_gib**: ~400 (over the CLAUDE.md 200 GB stop-and-ask line)
- **uv**: uv 0.12.10 (x86_64-unknown-linux-gnu)
- **python_system**: Python 3.14.4
- **python_project_venv**: Python 3.11.16
- **pytorch**: not installed in /home/user/vcc/.venv or .venv-ce; CUDA availability therefore n/a (would be False: no NVIDIA GPU)
- **network**: github / figshare / pypi reachable (2026-10-16 fetches)
- **cloud_colab_hpc**: UNKNOWN — needs the human: is Colab (Pro/Pro+), a cloud GPU account, or an HPC allocation available?
- **conclusion**: No local GPU training. Per the sprint rule: do not start local STATE training; linear model first; STATE -> Colab/cloud/HPC plan. A CPU-only STATE smoke test (install + 100-500 steps on a tiny/synthetic set) is still feasible and allowed.
