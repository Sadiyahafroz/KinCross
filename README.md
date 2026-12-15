# KinCROSS

**Cross-attention modelling of kinase–substrate compatibility.**
KinCROSS estimates how compatible a human protein kinase is with a candidate phosphorylation site (a serine, threonine or tyrosine residue), using protein sequence and AlphaFold-derived structure information.

> **Status:** manuscript in preparation. Atlas, model checkpoints and inference code are not yet publicly available and will be released with the publication (planned through Zenodo). This repository currently contains the web-server source code.
>
> Afroz S, Ray A. *KinCROSS: cross-attention modelling of kinase-family specificity and phosphosite recognition breadth.* In preparation. A full citation and DOIs will be added on publication.

## What KinCROSS does
- Scores a kinase against a candidate site and ranks all kinases for one site, or all sites of one protein for one kinase.
- Covers 397 human kinases. The manuscript atlas holds 464,604 candidate sites in 4,007 proteins; an extended precomputed matrix covers 383 kinases and 1,865,995 sites in 20,360 human proteins. Other proteins, sequences and structures can be scored on request.
- Combines frozen **SaProt** sequence + structure-token representations of the kinase and of a 101-residue window around the site with a **cross-attention** network. The reported score is the logit of the mean of three independently trained models (an ensemble).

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
| `webserver/` | Source code of the web resource; `webserver/DEPLOYMENT.md` explains how to set up your own server once the data is released |
| *(to be added)* | Inference code and model manifests, with the publication |

Detailed methods, benchmarks and limitations are given in the manuscript and on the web server's *Methods and evaluation* page (`webserver/app/web/evaluation.html`).

## Data and code availability
Not yet publicly available: prediction atlas, extended prediction matrix, model checkpoints, inference code. Release is planned with the publication; links will be added here.

## License
MIT for the code in this repository (see `LICENSE`). It does not cover the atlas, checkpoints or other data, whose terms will be given when they are released.

## Contact
Ray Lab, Department of Computational Biology, IIIT-Delhi.
