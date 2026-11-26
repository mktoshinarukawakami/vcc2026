# Questions to the VCC 2026 organizers (open)

Status (2026-10-14): drafted; sending requires the team (this repository cannot send it). No answer recorded.
Until an answer is recorded here, the production tooling submits at most what a human starts by hand: a second
final-phase submission is NOT automated, and nothing assumes latest / best / manual selection.

1. **Final-phase entry selection** — "During the final phase, if a team submits more than one successfully
   scored D/E/F entry, which entry is used for the final prize ranking: the latest successful submission, the
   best final-phase score, or an entry selected manually by the team?"
2. **Freeze / select** — "Is there a way (web UI or CLI) to freeze or select the entry that counts? The public
   CLI (vcc-cli 0.2.0) has no such command; `is_final` appears to be set by the server at creation time."
3. **Submission limit** — "Is there a separate submission limit during the final phase (per day / in total)?"
4. **Failed attempts** — "Do failed uploads, or submissions rejected at server-side validation, count toward
   that limit? (Local `vcc prep` runs presumably do not.)"

Known from the public CLI material (vcc-cli 0.2.0, CLI wiki): `is_final` is server-set for submissions created
in the final week ("counts toward final scoring"); no CLI command chooses an entry; the wiki does not state
which entry counts or how many are allowed.
