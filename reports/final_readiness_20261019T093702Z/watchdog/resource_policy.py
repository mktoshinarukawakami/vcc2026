"""Pure resource consistency audit of a pending policy; never selects a cap."""
from __future__ import annotations

from watchdog_rules import canonical_sha256, EXPECTED_RULESET_SHA256


def audit_resource_plan(policy, observations):
    """Compare supplied YAML/launcher/docs/scope facts against one draft.

    None is the explicitly uncapped old setting, never a zero or a request to
    increase limits. No command is built and no configuration is edited.
    """
    conflicts = []
    policy_sha = canonical_sha256(policy)
    if policy.get("status") != "PENDING_HUMAN_REVIEW" or policy.get("operational_activation") != "NOT_DONE":
        conflicts.append("UNSUPPORTED_OR_ACTIVATED_POLICY")
    if policy.get("launch_authorized") is not False or policy.get("automatic_cap_increase_allowed") is not False:
        conflicts.append("FORBIDDEN_AUTOMATIC_AUTHORIZATION_OR_ESCALATION")
    if policy.get("watchdog_rules_sha256") != EXPECTED_RULESET_SHA256:
        conflicts.append("WATCHDOG_RULESET_MISMATCH")
    ceiling = policy["current_user_ceiling"]
    stages = policy["required_stages"]
    if set(observations.get("stages", {})) != set(stages):
        conflicts.append("INCOMPLETE_STAGE_OBSERVATIONS")
    for stage in stages:
        evidence = observations.get("stages", {}).get(stage, {})
        limits = []
        for source in ("yaml", "launcher", "documentation", "effective_scope"):
            item = evidence.get(source)
            if not isinstance(item, dict):
                conflicts.append(f"{stage}:{source}:UNKNOWN_LIMITS")
                continue
            if item.get("policy_sha256") != policy_sha:
                conflicts.append(f"{stage}:{source}:SOURCE_OF_TRUTH_NOT_WIRED")
            pair = []
            pair_valid = True
            for key in ("memory_max_bytes", "memory_swap_max_bytes"):
                if key not in item:
                    conflicts.append(f"{stage}:{source}:{key}:UNKNOWN")
                    pair_valid = False
                    continue
                value = item[key]
                if value is None:
                    pair.append(None)
                    conflicts.append(f"{stage}:{source}:{key}:UNCAPPED_OUTSIDE_CURRENT_AUTHORIZATION")
                elif type(value) is not int or value <= 0:
                    pair_valid = False
                    conflicts.append(f"{stage}:{source}:{key}:INVALID")
                else:
                    pair.append(value)
                    if value > ceiling[key]:
                        conflicts.append(f"{stage}:{source}:{key}:EXCEEDS_CURRENT_AUTHORIZATION")
            # Malformed evidence already blocks the plan. Do not feed mutable
            # or nonnumeric values into the comparison set below.
            if pair_valid and len(pair) == 2:
                limits.append(tuple(pair))
        if len(set(limits)) > 1:
            conflicts.append(f"{stage}:YAML_LAUNCHER_DOC_SCOPE_CONFLICT")
    if observations.get("disk_allocation_decision") != "APPROVED_BY_HUMAN":
        conflicts.append("DISK_ALLOCATION_REVIEW_PENDING")
    if observations.get("watchdog_rules_sha256") != EXPECTED_RULESET_SHA256:
        conflicts.append("RUNTIME_WATCHDOG_RULESET_NOT_BOUND")
    # Even a consistent synthetic plan is a draft; no execution authorization.
    return {"status": "STOP_RESOURCE_POLICY_REVIEW", "policy_sha256": policy_sha,
            "ruleset_sha256": EXPECTED_RULESET_SHA256,
            "conflicts": sorted(set(conflicts)), "historical_safe_envelope_modified": False,
            "selected_or_increased_limits": None, "launch_authorized": False,
            "operational_activation": "NOT_DONE"}
