# KinCROSS

**Contextual protein modelling of kinase–substrate compatibility.**
KinCROSS estimates how compatible a human protein kinase is with a candidate phosphorylation site (a serine, threonine or tyrosine residue), using protein sequence and AlphaFold-derived structure information.

> **Status:** manuscript in preparation. This repository contains the **web-server source code** only. The prediction atlas and model checkpoints (Zenodo, DOI [10.5281/zenodo.24387961](https://doi.org/10.5281/zenodo.24387961)) and the inference and analysis code (Zenodo, DOI [10.5281/zenodo.24387994](https://doi.org/10.5281/zenodo.24387994)) are deposited; both records are restricted during peer review and are intended to be made public on acceptance (the licence will be stated then).
>
> Afroz S, Ray A. *Contextual protein modelling reveals the multiscale organisation of kinase–substrate compatibility.* In preparation. A full citation and DOIs will be added on publication.

## What KinCROSS does
- Scores a kinase against a candidate site and ranks all kinases for one site, or all sites of one protein for one kinase.
- Covers 397 human kinases: 383 are scored from their catalytic domain and 14 (lacking a complete annotated domain) from an alternative input. The manuscript atlas holds 464,604 candidate sites in 4,007 proteins. An extended precomputed matrix (383 kinases) covers 1,865,995 sites in 20,360 canonical human proteins. Beyond these, the live scorer accepts human UniProt accessions (including isoforms), pasted sequences and uploaded structures.
- Combines frozen **SaProt** sequence + structure-token representations of the kinase and of a 101-residue window around the site with a **cross-attention** network. The reported score is the logit of the mean of the sigmoid outputs of three independently trained models.

## What the scores mean (and do not)
- Scores are **uncalibrated compatibility scores**, not probabilities of phosphorylation and not experimental confirmation.
- The model **does not reliably identify the exact responsible kinase** at a site, and family-level attribution has not been established. Use KinCROSS to prioritise sites and hypotheses, alongside independent biological evidence.
- External annotations shown in the web server (reference databases, STRING, Human Protein Atlas) are context only and never change scores or rankings.

## Using the web server
1. **Explore:** type a site (`GSK3B S9`) to rank kinases, a kinase and protein (`CDK2 TP53`) to rank that protein's sites, or a protein (`TP53`) to browse its sites. Results can be downloaded as CSV.
2. **Predict:** score one kinase at one site. The substrate can be a gene name or UniProt ID (isoforms such as `P04637-2` included), a pasted sequence (15–5,700 residues) or an uploaded PDB/mmCIF structure (up to 6 MB). Positions are 1-based.
3. **Interpret:** read the percentile (share of that kinase's atlas sites with a lower score) together with the reference status. Click **Why?** for evidence and structural inputs.

The web server is currently available on a restricted network only. A public address will be given here when it is released.

## Repository layout
| Folder | Content |
|---|---|
| `webserver/` | Source code of the web resource and set-up instructions (`webserver/DEPLOYMENT.md`) |

Detailed methods, benchmarks and limitations are given in the manuscript and on the web server's *Methods and evaluation* page (`webserver/app/web/evaluation.html`).

## Data and code availability
- **This repository (GitHub):** source code of the web interface and its API.
- **Zenodo 10.5281/zenodo.24387961:** prediction atlas (383 catalytic-domain kinases × 464,604 sites) and the three model checkpoints. Restricted during peer review, intended to be made public on acceptance.
- **Zenodo 10.5281/zenodo.24387994:** code for model inference, atlas look-up, training, the cross-validation and peptide-library comparisons, figure generation and the scoring service (MIT licence). Restricted during peer review, intended to be made public on acceptance. Reviewer access: on request to the corresponding author.
- **Not deposited:** the extended full-proteome matrix (lab web server only) and the kinase–substrate training tables, which are compiled from resources whose licences restrict redistribution.

This repository alone does not run end to end, and the Zenodo atlas does not by itself provide the files the server reads at start-up (for example the `sequence` column of the site table, `release.json`, `structure_confidence.npy`, the evidence database and the result files in `analysis/`). `webserver/DEPLOYMENT.md` lists each required file, whether it is deposited, and where it comes from. Tested with Python 3.10.12 (Linux x86-64).

## License
MIT for the code in this repository (see `LICENSE`). It does not cover the atlas, checkpoints or other data; the licence of the data records will be stated when they are made public.

## Contact
Ray Lab, Department of Computational Biology, IIIT-Delhi.
