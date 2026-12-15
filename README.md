# KinCROSS

**Cross-attention modelling of kinase–substrate compatibility.**
KinCROSS estimates how compatible a human protein kinase is with a candidate phosphorylation site (a serine, threonine or tyrosine residue), using protein sequence and AlphaFold-derived structure information.

> **Status:** manuscript in preparation. Atlas, model checkpoints and inference code are not yet publicly available and will be released with the publication (planned through Zenodo). This repository currently contains the web-server source code.
>
> Afroz S, Ray A. *KinCROSS: cross-attention modelling of kinase-family specificity and phosphosite recognition breadth.* In preparation. A full citation and DOIs will be added on publication.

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
The prediction atlas and model checkpoints (Zenodo) and the portable inference code (Zenodo) are to be made public with the publication; DOIs will be added here once they resolve. The extended prediction matrix is available through the web server only. This repository alone does not run end to end: the atlas files, the evidence database and the live scoring service (GPU) are required (see `webserver/DEPLOYMENT.md`).

## License
MIT for the code in this repository (see `LICENSE`). It does not cover the atlas, checkpoints or other data, whose terms will be given when they are released.

## Contact
Ray Lab, Department of Computational Biology, IIIT-Delhi.
