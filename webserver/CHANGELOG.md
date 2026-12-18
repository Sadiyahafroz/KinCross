# Changelog
## Unreleased (documentation and text only)
* Data and code availability now cite the final Figshare records (dataset DOI 10.6084/m9.figshare.35398567, software DOI 10.6084/m9.figshare.35398948) in `DEPLOYMENT.md`, `README.md`, the About text in `index.html` and the data-availability paragraph in `evaluation.html`. No code, model, score or atlas change; the deployed version number is unchanged.
## 1.7.2 (2026-12-18)
* Methods and evaluation page: benchmark cohort corrected to 29,484 pairs; the 0.749 and 0.754 values are attributed to KC and KC-R, the models trained for that benchmark (not the released ensemble, and not the first-256 input), as in the manuscript; AlphaFold provenance statement follows the manuscript Methods; data-availability statements give the DOIs of the data and code records; citation title updated.
* Fix: kinases without a family or group label (SBK3, RIOK2) are labelled `Unassigned`; `/api/kinases` previously failed with a server error for these entries. Added `app/kinmeta.py` and `tests/check_kinase_metadata.py`.
* Added `KINCROSS_HOME` setting, `DEPLOYMENT.md` (with a file-by-file table of what the server needs) and example service/proxy files. No change to scores, model logic or atlas values.
## 1.7.1 (2026-12-15)
Corrections after an independent audit: contextual-evidence evaluation described as a post-hoc analysis with labelled weightings and controls; evidence-badge wording; standardised-score description; structure provenance statement; public model name.
## 1.7.0 (2026-12-14)
Minimal About page; separate Methods and evaluation page; reorganised Help.
## 1.6.x
Isoform-specific structure viewers with provenance labels; universal "model input region" wording.
## 1.5.0
Correct resolution of isoform accessions ending in -1 that are not canonical.
