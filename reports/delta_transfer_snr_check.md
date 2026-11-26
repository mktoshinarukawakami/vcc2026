# Delta transfer: correlation source + post-render SNR

## Jurkat (184 targets, 8125 genes)

### Verification 1: correlation source

- (1) raw delta (pre-kappa, pre-render): n=16836, mean=0.6196, median=0.8014, p5=0.0000, p95=0.8542
- (2) delta=0 render (bootstrap noise only): n=16836, mean=0.0055, median=0.0048, p5=-0.0408, p95=0.0548
- (3) full render (locked config): n=16836, mean=0.0377, median=0.0383, p5=-0.0207, p95=0.0941
- real data reference (from pert_correlation_structure.md): mean~0.09

### Verification 2: post-render signal-to-noise

- recovered-vs-injected cosine: mean=0.2336, median=0.2243, n=162
- SNR ||injected||/||recovered-injected||: mean=0.1733, median=0.1836, n=184

## RPE1 (185 targets, 8115 genes)

### Verification 1: correlation source

- (1) raw delta (pre-kappa, pre-render): n=17020, mean=0.5255, median=0.7276, p5=0.0000, p95=0.7981
- (2) delta=0 render (bootstrap noise only): n=17020, mean=0.0060, median=0.0052, p5=-0.0436, p95=0.0574
- (3) full render (locked config): n=17020, mean=0.0236, median=0.0231, p5=-0.0301, p95=0.0785
- real data reference (from pert_correlation_structure.md): mean~0.09

### Verification 2: post-render signal-to-noise

- recovered-vs-injected cosine: mean=0.1826, median=0.1780, n=156
- SNR ||injected||/||recovered-injected||: mean=0.1247, median=0.1365, n=185

## Interpretation: the diagnosis needs correcting, not just refining

**(1) raw delta correlation (0.62/0.53) matches the earlier "predicted
matrix" measurement almost exactly** -- confirming the shared correlation
originates in the ORION TRANSFER SIGNAL itself, not the renderer's bootstrap
mechanics. **(2) delta=0 render alone produces ~0.006 correlation** --
essentially zero, well BELOW even the real data's 0.09 -- the bootstrap/
restore/rounding pipeline does not manufacture shared structure on its own.
This answers verification 1 cleanly: **the renderer is not the source;
orion's transfer signal is.**

**However, (3) full render (the actually-injected signal put through the
real renderer) measures only 0.038/0.024 correlation** -- LOWER than both
(1) and the real reference (0.09), not higher. This means the object
`pert_correlation_structure.md` measured as "PREDICTED (unwhitened)"
(0.62/0.53) was the RAW INJECTED delta, which is NOT what PDS actually
scores -- PDS scores something derived from the rendered cells/profile,
which (3) approximates far more faithfully. **The earlier framing --
"predicted profiles are too similar to each other" -- was measuring the
wrong intermediate object and is likely not the real mechanism.**

**Verification 2 reveals the actual mechanism**: recovered-vs-injected
cosine is only 0.18-0.23 (the rendered profile barely resembles the signal
that was supposed to produce it), and SNR = ||injected||/||recovered-
injected|| is 0.12-0.17 -- **render noise is ~6-8x LARGER than the injected
signal itself** at kappa=0.01. The rendered profile is mostly noise, weakly
tethered to the intended delta. A profile that's ~85-90% noise will match
its OWN real target about as well as a random other target under a
ranking/cosine discrimination metric -- **this is a low-SNR problem, not an
inter-perturbation over-correlation problem.** It also explains why Gram
whitening (which decorrelates the INJECTED delta matrix, an object PDS
barely sees directly) only produced a modest gain: it was optimizing an
upstream quantity once removed from what's actually scored.

**Tension this creates**: raising kappa is the direct lever to raise SNR,
but kappa=0.05 was already harness-rejected on avg_score (worse NMAE,
reports/renderer_z_branching_v2.md) -- because raw sign accuracy is only
~60-63%, amplifying delta amplifies wrong-signed error at the same rate as
correct-signed signal. NMAE wants low kappa (near the "no signal" floor);
PDS wants enough kappa to clear the render-noise floor. These pull in
different directions and were not previously measured separately -- avg_score
sweeps so far only show the NET effect, not the PDS-specific one. Not yet
resolved here.
