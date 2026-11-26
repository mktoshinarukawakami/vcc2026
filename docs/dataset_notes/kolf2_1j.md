# KOLF2.1J genome-scale CRISPRi perturbation atlas (2026-09-16)

User-relayed candidate 5th vote source. Investigated via web search + public
figshare API (no download attempted or completed -- see blocker below).

## Identity

Doctor, Nourreddine, Mali et al., "A genome-scale CRISPRi perturbation atlas
of human induced pluripotent stem cells", Nature Biotechnology 2026
(preprint: bioRxiv 10.1101/2024.11.03.621734). KOLF2.1J hiPSC reference
line, 11,739 targeted genes (11,692 with a resolvable gene_id in the
manifest we checked), >2.5 million single cells, median >5,000 UMI/cell.
CM4AI (Bridge2AI Cell Maps for AI) consortium project, UC San Diego.

## Coverage (CONFIRMED)

Target gene manifest (`psp/notebooks/input_files/gene_ids.txt` in the
project's public analysis-code GitHub repo,
https://github.com/y-doctor/KOLF2.1J_Perturbation_Cell_Atlas, no data
download needed for this check): **282/300 (94%) of the official VCC2026
panel is covered** -- the best coverage of any source considered this
session (K562-GWPS 271/300, H1_2025 25/300). 18 official targets missing:
CHKB, DTNBP1, EPHB2, IFNGR2, IL10RB, LENG1, MTM1, PBLD, PSMB9, RSRC1, SNRK,
STK3, TBC1D19, TBCK, TESK2, TRIP4, TTBK2, ZC2HC1A.

## Data access

Public, CC BY 4.0, on Figshare+ (DOI 10.25452/figshare.plus.27261219,
article id 27261219, confirmed via the PUBLIC `api.figshare.com/v2/articles/27261219`
endpoint -- `is_public: true`, `download_disabled: false`, no auth needed
for metadata). Files:

| file | size |
|---|---|
| KOLF_Pan_Genome_QC_Filtered.h5ad | 176 GB (full dataset) |
| KOLF_Strong_Perturbations.h5ad | 43.5 GB (1655 "strong perturbation" genes + NTC subset) |
| KOLF_Chromatin_Modifiers_QC_Filtered.h5ad | 4.6 GB (pilot, chromatin modifiers only) |
| KOLF_Metabolic_Enzymes_QC_Filtered.h5ad | 7.0 GB (pilot, metabolic enzymes only) |

## BLOCKER (R1: human judgment needed)

Every figshare/figshare.plus download endpoint tried (interactive share-link
page, direct `ndownloader.figshare.com/files/<id>`, with/without the
`private_link` token, various browser-like headers) returns an AWS WAF
JavaScript bot-challenge (`x-amzn-waf-action: challenge`) -- this requires a
real browser to solve; no request-crafting from this environment gets past
it. A presigned S3 URL the user obtained separately
(`s3-eu-west-1.amazonaws.com/pstorage-plus-7003492043/64650261/...`) also
failed every attempt: it carried only a 10-second expiry
(`X-Amz-Expires=10`), which cannot survive a chat round-trip regardless of
how quickly either side acts (confirmed empirically across 3 attempts, each
signed at a different timestamp, each already expired by the time the
request landed here).

**Path forward requires the user**: download the target file in their own
browser (solves the WAF challenge naturally) and transfer it onto this
machine's filesystem directly (e.g. `scp`/`rsync` into `data/raw/kolf2.1j/`),
or obtain a presigned URL with a longer expiry (minutes, not seconds) if
their tooling allows setting that. Not pursued further without one of
these.

## If ingested: processing constraints to plan for

Full raw file needs ~1TB RAM per the project's own README recommendation
(32-64 cores). Even the 43.5GB "Strong Perturbations" subset likely needs
chunked/backed-mode processing on this 25GB box (R5: never `sc.read_h5ad`
in full). `KOLF_Strong_Perturbations.h5ad`'s exact overlap with our 282
-covered official targets is NOT yet checked (the "strong perturbation"
selection might drop some).
