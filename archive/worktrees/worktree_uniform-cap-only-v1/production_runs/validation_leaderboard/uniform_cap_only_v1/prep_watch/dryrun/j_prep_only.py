import sys
from pathlib import Path
sys.path.insert(0,'/home/user/vcc/reports/validation_leaderboard/uniform_cap_only_v1_build_20261019T123950Z/prep_readiness')
from candidate_prep import scope_wrapper
raise SystemExit(scope_wrapper(Path('/home/user/vcc/worktrees/uniform-cap-only-v1/production_runs/validation_leaderboard/uniform_cap_only_v1/prep_watch/dryrun/launch_config.json')))
