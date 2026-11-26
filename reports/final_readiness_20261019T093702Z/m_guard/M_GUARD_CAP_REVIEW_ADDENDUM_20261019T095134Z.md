# M guard cap cross-review addendum

VERIFIED: the unactivated readiness prototype's stored-only cap check allowed an arithmetic-consistent stored m=1.7 to mask an uncapped recomputation of 1.7000000000000002. This was a real prototype defect found by independent review; it did not run in Safe or affect the earlier PB sealed decision.

The guard now compares **both stored and uncapped recomputed requirements to 1.7 exactly**, independently of arithmetic `isclose` tolerance. Either requirement above cap gives STOP_FOR_M_REVIEW and allowed_m=null. Original stored_m and recomputed_required_m remain separate; cap_review_required_m is their maximum valid requirement and explicit decision-basis fields identify the over-cap source. No value is clamped or substituted. The extra B/claim projection at cap_review_required_m is labelled ESTIMATE, never a measured render.

VERIFIED synthetic regression: B=.32871972318339093, claim=1, stored m=1.7, uncapped recomputed m=nextafter(1.7,+Inf)=1.7000000000000002 now STOPs. Exact valid 1.69/1.70 continuation cases still pass. The pre-derive API uses the same validator; it grants no continuation without a persisted artifact.

Final suite: **29 tests PASS, 0 failures/errors/skips**, 0.025150481 seconds, maximum RSS 23,752 KiB. These are synthetic tests only, not production acceptance. Source hashes and exact receipt are in the matching addendum JSON. The original 28-test audit/receipts are retained unchanged and are superseded for current source identity/test count by this addendum.

No Safe/production/config/frozen or earlier-report edits, model evaluation, heavy job, render, prep, submission or upload occurred. The guard remains NOT_CONNECTED; future observation-capture/integration authorization blockers from the prior audit remain. This readiness fix does not reopen the closed PB route.
