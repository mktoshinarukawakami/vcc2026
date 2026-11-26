# Questions to the VCC 2026 organizers (open)

1. **Final-phase entry selection and limit** (asked 2026-10-13, no answer yet)

   "During the final phase, if a team submits more than one successfully scored D/E/F entry, which entry is
   used for the final prize ranking: the latest successful submission, the best final-phase score, or an entry
   selected manually by the team? Is there a separate submission limit during the final phase?"

   What we know from the public CLI material (vcc-cli 0.2.0 and the CLI wiki): `is_final` is set by the server
   when a submission is created in the final week ("counts toward final scoring"); there is no CLI command to
   choose an entry; the wiki does not say which entry counts or how many are allowed. Until answered, no
   automatic submission logic may assume latest, best or manual selection.
