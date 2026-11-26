import json, sys
from pathlib import Path
sys.path[:0] = ['/home/user/vcc_final_official/src', '/home/user/vcc_final_official/scripts', '/home/user/vcc_final_official/scripts/production']
import final_safe_build as drv
STAGE, LABEL = 'prep_dry_run', 'J_prep_dry_run'
st = drv.load_state()
need = ["G", "H1", "H2", "H3", "H4", "I"]
if not all(st["steps"].get(s, {}).get("status") == "PASS" for s in need):
    print("refused: build steps not all PASS", flush=True); sys.exit(4)
if STAGE == "prep" and (st.get("prep_dry_run") or {}).get("gate", {}).get("status") != "PASS":
    print("refused: no dry-run PASS recorded", flush=True); sys.exit(4)
head, dirty = drv.git_head()
if head != st["head"] or dirty:
    drv.stop(st, "J", f"HEAD changed or dirty ({st['head']} -> {head}, dirty {dirty})")
rc, rec = drv.pipeline(st, LABEL, [STAGE])
r, g = drv.gate()
print(json.dumps(dict(rc=rc, state=g["state"])), flush=True)
sys.exit(rc)
