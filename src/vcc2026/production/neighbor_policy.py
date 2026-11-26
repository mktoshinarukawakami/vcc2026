"""Neighbor (cis) policies: whether the CPM-side render D gets the 2-50 kb neighbor cap.

legacy_toki315_v0    validation only. Reproduces the frozen baseline toki315_20261013: the CPM-side 2-50 kb cap on
                     the contexts the validation profile lists in `legacy_cpm_cap_contexts` (A), not on the others
                     (B, C). Selectable only by the validation adapter; any final adapter specifying it STOPs.
uniform_cis_cap_v1   final production. The existing 2-50 kb CPM cap (neighbors.apply_cap, unchanged) on EVERY
                     context. No per-context switch, no dependence on context label, file name or suffix; the pair
                     tables come from each context's own target list (pairs stage).

Everything else is identical under both policies: promoter (<= 2 kb) rule, bins, cap values, Orion sign gate,
the "replace only when D is above the cap" condition, the pb-side D (always capped), weights, anti-share, donor
SVD, ctrl cov, z-ramp, clip, norms, emitter, collapse, seeds, m, target list, gene axis.
"""
from __future__ import annotations

LEGACY = "legacy_toki315_v0"
UNIFORM = "uniform_cis_cap_v1"
POLICIES = {LEGACY: "validation_only", UNIFORM: "final"}
FINAL_ALLOWED = (UNIFORM,)
LEGACY_ADAPTERS = ("validation_abc_adapter",)
FINAL_ADAPTERS = ("mock_final_adapter", "official_final_adapter")


class NeighborPolicyStop(RuntimeError):
    pass


def check_profile(profile: dict, adapter_name: str) -> str:
    """The neighbor policy of a run profile, or NeighborPolicyStop when it is not allowed for that adapter."""
    pol = profile.get("neighbor_policy")
    if pol not in POLICIES:
        raise NeighborPolicyStop(f"STOP: unknown neighbor policy {pol!r} (allowed: {sorted(POLICIES)})")
    if adapter_name in FINAL_ADAPTERS and pol not in FINAL_ALLOWED:
        raise NeighborPolicyStop(f"STOP: {adapter_name} allows only {FINAL_ALLOWED}; {pol!r} is validation-only and "
                                 "forbidden in final production")
    if pol == LEGACY and adapter_name not in LEGACY_ADAPTERS:
        raise NeighborPolicyStop(f"STOP: {pol} is selectable only by {LEGACY_ADAPTERS}, not {adapter_name}")
    if pol == UNIFORM and "legacy_cpm_cap_contexts" in profile:
        raise NeighborPolicyStop(f"STOP: {UNIFORM} takes no per-context cap switch (legacy_cpm_cap_contexts present)")
    if pol == LEGACY and not isinstance(profile.get("legacy_cpm_cap_contexts"), dict):
        raise NeighborPolicyStop(f"STOP: {LEGACY} needs the validation profile's legacy_cpm_cap_contexts map")
    return pol


def check_spec(spec) -> str:
    return check_profile(spec.profile, spec.adapter.get("name", ""))


def cpm_cap_applies(spec, context_id: str) -> bool:
    """Whether the CPM-side render D of this context gets the 2-50 kb cap."""
    pol = check_spec(spec)
    if pol == UNIFORM:
        return True
    return bool(spec.profile["legacy_cpm_cap_contexts"].get(context_id, False))
