#!/bin/bash
# usage: train_smoke.sh <run_name> <seed> <max_steps>
set -euo pipefail
SB=/home/user/vcc_state_sandbox
export WANDB_MODE=disabled MPLBACKEND=Agg OMP_NUM_THREADS=${THREADS:-4} MKL_NUM_THREADS=${THREADS:-4} PYTHONHASHSEED=0
cd $SB/smoke
exec $SB/.venv/bin/state tx train \
  data.kwargs.toml_config_path=$SB/smoke/cfg/smoke.toml \
  data.kwargs.num_workers=0 data.kwargs.pin_memory=false \
  data.kwargs.batch_col=batch_var data.kwargs.pert_col=target_gene \
  data.kwargs.cell_type_key=cell_type data.kwargs.control_pert=non-targeting \
  data.kwargs.output_space=all \
  training.max_steps=$3 training.val_freq=100 training.ckpt_every_n_steps=100 \
  training.batch_size=4 training.train_seed=$2 \
  model=state_sm model.kwargs.cell_set_len=16 model.kwargs.hidden_dim=64 \
  model.kwargs.transformer_backbone_kwargs.intermediate_size=128 \
  model.kwargs.transformer_backbone_kwargs.num_hidden_layers=2 \
  model.kwargs.transformer_backbone_kwargs.num_attention_heads=4 \
  model.kwargs.transformer_backbone_kwargs.num_key_value_heads=4 \
  model.kwargs.transformer_backbone_kwargs.head_dim=16 \
  use_wandb=false output_dir=$SB/smoke/runs name=$1 "${@:4}"
