# KinCROSS

**Contextual protein modelling of kinase–substrate compatibility**

KinCROSS predicts how compatible a kinase is with a phosphorylation site, using protein sequence and predicted structure. It combines frozen [SaProt](https://github.com/westlake-repl/SaProt) representations of the kinase and of a 101-residue window around the site through cross-attention, and averages three independently trained models.

Scores are **relative compatibility logits, not probabilities** that a kinase phosphorylates a site. Use them to prioritise hypotheses; kinase and family assignments need independent validation.

## What you can do

| Task | Example |
|---|---|
| Rank kinases for a site | `GSK3B S9` |
| Rank sites on a protein for a kinase | `CDK2 TP53` |
| Browse a protein | `TP53` |
| Score your own protein | UniProt accession, sequence, or PDB/mmCIF structure |
| Export results | CSV download (web server) or CSV/Python (standalone) |

## Two ways to use KinCROSS

**1. Web server** (`webserver/`): search, structure view, evidence from external resources, downloads. Currently available on the institutional network only. The extended prediction matrix is only available here.

**2. Standalone package** (`standalone/`): run the released model on your own machine, **GPU recommended** (CPU works, about 55× slower).

```bash
cd standalone && pip install .
kincross fetch checkpoints --dest data                    # model weights (Zenodo, sha256-checked)
huggingface-cli download westlake-repl/SaProt_650M_AF2 --local-dir SaProt_650M_AF2
# Foldseek: conda install -c conda-forge -c bioconda foldseek
kincross score --kinase CDK2 --substrate P04637 --position 315 --checkpoints data --saprot SaProt_650M_AF2
kincross batch sites.csv scores.csv --all-kinases --checkpoints data --saprot SaProt_650M_AF2
```

Positions are 1-based. Inputs: UniProt accession (AlphaFold model), your own sequence, a PDB/mmCIF file, or sequence plus structure. Every failure is reported with a clear error code. See [standalone/README.md](standalone/README.md) for installation, inputs, outputs and hardware.

## Prediction coverage

| | Manuscript atlas | Extended atlas (web server) |
|---|---:|---:|
| Kinases | 383 | 383 |
| Human proteins | 4,007 | 20,360 |
| Candidate S/T/Y sites | 464,604 | 1,865,995 |

Fourteen further kinases without an annotated catalytic domain (ATM, ATR, BAZ1B, BCR, CHKA, FAM20C, KALRN, MASTL, MTOR, PIK3CA, PIK3CG, PRKDC, SMG1, TRIO) are scored from their first 256 residues. They are available in the web server and, on request, in the standalone package (397 kinases in total); they are not part of the manuscript atlas.

## Model

* **Kinase input:** catalytic-domain region (up to 604 residues) of the SaProt embedding of the full kinase.
* **Substrate input:** 101-residue window centred on the site; structure tokens from AlphaFold models (residues with pLDDT < 70 masked).
* **Output:** `logit(mean of the three seed probabilities)`. Optional standardised scores in the web server compare kinases at one site and differ from the within-kinase z-score used in the manuscript.

## Validation of the standalone package

On a GPU server, the package reproduced the released web-server scores for seven reference kinase–site pairs to within 1.2e-5 logit on CPU and 4.3e-6 on GPU, and CPU and GPU agree to 1.3e-6. Throughput on one H100 was about 1,000 kinase–site pairs per second; embedding a protein took 0.02–0.18 s. Details and limitations: [standalone/TEST_REPORT.md](standalone/TEST_REPORT.md).

## Data and code availability

| Resource | Location |
|---|---|
| Web-server source code | [`webserver/`](webserver/) |
| Standalone inference package | [`standalone/`](standalone/) |
| Prediction atlas, model checkpoints (and kinase embeddings, once added) | [Zenodo dataset](https://doi.org/10.5281/zenodo.24387961) |
| Inference, training and analysis code | [Zenodo software](https://doi.org/10.5281/zenodo.24387994) |

The Zenodo records are currently restricted; access can be requested from the corresponding author. Training data come from published resources whose licences differ and are not redistributed. Full web-server deployment needs data assets that are not in this repository; see [DEPLOYMENT.md](webserver/DEPLOYMENT.md).

Third-party components used by the standalone package are not bundled: SaProt (MIT), Foldseek (GPL-3.0), AlphaFold DB models (CC-BY-4.0), UniProt (CC-BY-4.0). See [standalone/LICENCE_NOTES.md](standalone/LICENCE_NOTES.md).

## Citation

Afroz, S. & Ray, A. *Contextual protein modelling reveals the multiscale organisation of kinase–substrate compatibility.* Manuscript in preparation.

Please also cite SaProt (Su et al., ICLR 2024) and AlphaFold (Jumper et al., Nature 2021; Varadi et al., Nucleic Acids Res 2022).

## Licence

Source code: MIT. Data and model assets: see the Zenodo records for their licence terms.

## Contact

Ray Lab, Department of Computational Biology, Indraprastha Institute of Information Technology Delhi (IIIT-Delhi)
