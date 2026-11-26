"""Seed policies for the production pipeline. Every random stream is obtained from a policy, never from a
loop index, and every seed handed out is recorded per (context, target, stage).

keyed_v1 (final contexts): each stream's seed is derived from a stable key
    sha256(f"keyed_v1|{global_seed}|{context_id}|{target_id}|{stage}") -> first 8 bytes, little endian
  so a context-target result never depends on context order, target order, which contexts are rendered in the
  same process, or how many targets a context has. Context-level streams use target_id "*".

legacy_toki315_v0 (validation compatibility only): reproduces the RNG positions of the submitted model
  toki315_20261013 exactly:
    render cell draw: rng_master = default_rng(global_seed); one rng_master.integers(0, 2**31 - 1) per target,
                      contexts in spec order, targets in spec order (A then B then C in the validation spec)
    IPF:              dual_moment_emitter.seed_for(f"{context}:{target}", global_seed)
    collapse:         one stream per context, default_rng(global_seed + 1000 + ord(context_id)), consumed per
                      target in spec order
    z-ramp n_pred:    one stream per context call, default_rng(424242) (+7 for the post-z-ramp count)
    z-ramp bound:     default_rng(424242 + 199)
  It is order-dependent by construction and is only valid for the validation spec it was recorded on.
"""
from __future__ import annotations

import hashlib

import numpy as np

ZRAMP_SEED = 424242


def _seed_for(target: str, seed: int) -> int:
    # identical to dual_moment_emitter.seed_for (kept here so the policy has no script import)
    return (int.from_bytes(hashlib.sha256(target.encode()).digest()[:4], "little") + seed) % 2**32


class SeedRecorder:
    def __init__(self):
        self.rows = []

    def add(self, context, target, stage, kind, value):
        self.rows.append(dict(context=context, target=target, stage=stage, kind=kind, value=str(value)))

    def table(self):
        return list(self.rows)


class KeyedV1:
    name = "keyed_v1"

    def __init__(self, global_seed: int, recorder: SeedRecorder | None = None):
        self.global_seed = int(global_seed)
        self.rec = recorder or SeedRecorder()

    def key(self, context: str, target: str, stage: str) -> int:
        h = hashlib.sha256(f"keyed_v1|{self.global_seed}|{context}|{target}|{stage}".encode()).digest()
        return int.from_bytes(h[:8], "little")

    def _rng(self, context, target, stage):
        k = self.key(context, target, stage)
        self.rec.add(context, target, stage, "keyed_rng", k)
        return np.random.default_rng(k)

    def render_cell_seed(self, context: str, target: str) -> int:
        s = self.key(context, target, "render_cells") % (2**31 - 1)
        self.rec.add(context, target, "render_cells", "int", s)
        return s

    def ipf_seed(self, context: str, target: str) -> int:
        s = self.key(context, target, "ipf") % 2**32
        self.rec.add(context, target, "ipf", "int", s)
        return s

    def collapse_rng(self, context: str, target: str):
        return self._rng(context, target, "collapse")

    def zramp_npred_rng_for_target(self, context: str, phase: str):
        """callable(i, target) -> Generator, one independent stream per target (None would mean legacy)."""
        return lambda i, t: self._rng(context, t, f"zramp_npred_{phase}")

    def zramp_delta_rng_for_target(self, context: str):
        return lambda i, t: self._rng(context, t, "zramp_delta")

    def zramp_bound_rng(self, context: str):
        return self._rng(context, "*", "zramp_bound")


class LegacyToki315V0:
    name = "legacy_toki315_v0"

    def __init__(self, global_seed: int, context_targets: list[tuple[str, list[str]]],
                 recorder: SeedRecorder | None = None):
        """context_targets: [(context_id, targets in spec order)] in spec context order."""
        self.global_seed = int(global_seed)
        self.rec = recorder or SeedRecorder()
        master = np.random.default_rng(self.global_seed)
        self._cell = {}
        for ctx, targets in context_targets:
            for t in targets:
                self._cell[(ctx, t)] = int(master.integers(0, 2**31 - 1))
        self._collapse = {}
        self._collapse_pos = {}

    def render_cell_seed(self, context: str, target: str) -> int:
        s = self._cell[(context, target)]
        self.rec.add(context, target, "render_cells", "rng_master_draw", s)
        return s

    def ipf_seed(self, context: str, target: str) -> int:
        s = _seed_for(f"{context}:{target}", self.global_seed)
        self.rec.add(context, target, "ipf", "seed_for", s)
        return s

    def collapse_rng(self, context: str, target: str):
        if context not in self._collapse:
            if len(context) != 1:
                raise ValueError("legacy_toki315_v0 collapse seeding needs a one-character context id")
            self._collapse[context] = np.random.default_rng(self.global_seed + 1000 + ord(context))
            self._collapse_pos[context] = 0
        self._collapse_pos[context] += 1
        self.rec.add(context, target, "collapse", "context_stream_call",
                     f"default_rng({self.global_seed}+1000+ord({context!r}))#{self._collapse_pos[context]}")
        return self._collapse[context]

    def zramp_npred_rng_for_target(self, context: str, phase: str):
        self.rec.add(context, "*", f"zramp_npred_{phase}", "legacy_single_stream",
                     ZRAMP_SEED + (7 if phase == "after" else 0))
        return None   # None -> zramp_inflation.n_pred_per_target uses its legacy single stream

    def zramp_delta_rng_for_target(self, context: str):
        self.rec.add(context, "*", "zramp_delta", "legacy_single_stream", ZRAMP_SEED)
        return None

    def zramp_bound_rng(self, context: str):
        self.rec.add(context, "*", "zramp_bound", "legacy_fixed", ZRAMP_SEED + 199)
        return np.random.default_rng(ZRAMP_SEED + 199)


def make_policy(spec, recorder: SeedRecorder | None = None):
    prof = spec.profile
    name, seed = prof["seed_policy"], int(prof["global_seed"])
    if name == KeyedV1.name:
        return KeyedV1(seed, recorder)
    if name == LegacyToki315V0.name:
        return LegacyToki315V0(seed, [(c.context_id, list(c.targets)) for c in spec.contexts], recorder)
    raise ValueError(f"unknown seed policy {name}")


def policy_job_block(spec) -> dict:
    """What a stage subprocess needs to rebuild the same policy (written into stage job files)."""
    return dict(name=spec.profile["seed_policy"], global_seed=int(spec.profile["global_seed"]),
                context_targets=[[c.context_id, list(c.targets)] for c in spec.contexts])


def policy_from_job(job: dict, recorder: SeedRecorder | None = None):
    b = job["seed_policy"]
    if b["name"] == KeyedV1.name:
        return KeyedV1(b["global_seed"], recorder)
    if b["name"] == LegacyToki315V0.name:
        return LegacyToki315V0(b["global_seed"], [(c, list(t)) for c, t in b["context_targets"]], recorder)
    raise ValueError(f"unknown seed policy {b['name']}")
