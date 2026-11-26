# Prep resource measurement limitation

VERIFIED / no real prep was run. The wrapper's `watch.peak_rss_gib`, `watch.peak_mem_gib`, and `watch.peak_swap_scope_gib` retain the original watchdog's5-second sampled observations. They must be labelled **observed sampled maxima / lower bounds**, not exact whole-job peaks. Peak RSS can be missed between samples; cgroup peak files may disappear before the last sample.

The accepted Safe wrapper separately parsed the finished scope's journal `Consumed ... memory peak ... memory swap peak` line. This candidate wrapper does not yet capture that final journal receipt. Root integration must add it, or separately preserve/read it, before reporting actual full-prep resource peaks. Missing final memory/swap values remain UNKNOWN; absence of a swap phrase must not silently become0. Sampled RSS and final scope memory are different measures and must not be conflated.

This is an additional operational NOT_DONE item. Code and33 synthetic tests remain unchanged and PASS. Real prep, systemd scope launches, power changes, authentication, submit/upload, and Safe modifications remain0 for this subtask.
