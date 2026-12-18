# Deploying the KinCROSS web server

The web server is a **front end**. It needs (1) the precomputed atlas files, (2) an offline evidence resource and (3) a separate **live scoring service** that runs the three KinCROSS checkpoints on a GPU. None of these is included in this repository. The atlas and the three checkpoints are deposited at Figshare (DOI 10.6084/m9.figshare.35398567), and the inference and scoring code at Figshare (DOI 10.6084/m9.figshare.35398948); both records are under embargo during peer review (intended to be made public on acceptance). The evidence reader `app/evidence/lookup_evidence.py` is included, but not its database.

## Architecture
```
browser ──► reverse proxy (optional) ──► this app (uvicorn, port 8062)
                                            ├─ reads atlas / evidence files from KINCROSS_HOME
                                            └─ calls the live scoring service (KINCROSS_SCORER_URL)
live scoring service ──► KinCROSS checkpoints, SaProt embeddings, AlphaFold structure retrieval
```
Precomputed Explore results work without the scoring service; Predict and live rankings need it.

## Requirements
Python 3.10 (tested: 3.10.12, Linux x86-64; other versions untested). The pinned packages in `requirements.txt` install in a fresh virtual environment in about 20 s; enough RAM for the memory-mapped atlas arrays (not benchmarked); outbound HTTPS to `alphafold.ebi.ac.uk` and `rest.uniprot.org` (structure viewer and isoform checks). A GPU is needed only by the scoring service, not by this app.

## Configuration (environment variables)
| Variable | Meaning | Default |
|---|---|---|
| `KINCROSS_HOME` | Folder that contains `data/` and `app/` | folder above `app/` |
| `KINCROSS_SCORER_URL` | Address of the live scoring service | `http://127.0.0.1:8072` |

## Expected files under `KINCROSS_HOME`
The prediction atlas deposited at Figshare (DOI 10.6084/m9.figshare.35398567, under embargo during peer review) holds `kinases.tsv`, `sites.tsv`, `scores.npy`, `kinase_mean.npy`, `site_mean.npy`, `site_percentile.npy`, `structure_sources.tsv`, `excluded_sites.tsv`, `MANIFEST.json` and `README.md`. **It is not a drop-in `data/atlas_rc2/candidate/` folder**: the server needs the following additional items, which are not in that deposit.

| Path (under `KINCROSS_HOME`) | In the Figshare atlas? | What it is and how to obtain it |
|---|---|---|
| `data/atlas_rc2/candidate/kinases.tsv`, `scores.npy`, `kinase_mean.npy`, `structure_sources.tsv` | yes | copy from the atlas archive |
| `data/atlas_rc2/candidate/sites.tsv` | **only without the `sequence` column** | `main.py` reads `accession, position_1based, site, gene, sequence`; the deposited table has no `sequence` column (it holds the 101-residue window around each site, shown as the site window). It must be added from the UniProt canonical sequences of the 4,007 atlas proteins; this repository contains no script for it, and the server fails at start-up without the column. |
| `data/atlas_rc2/candidate/release.json` | no | release metadata (name, kinase and site counts, model identifier); not deposited, and no template is provided |
| `data/atlas_rc2/evidence_v1/structure_confidence.npy` | no | array of shape (2, number of sites): pLDDT at the site and median pLDDT of the local window, computed from the AlphaFold files listed in `structure_sources.tsv`; not deposited, and no script is provided |
| `data/factors/subcellular_location.tsv.zip`, `rna_tissue_consensus.tsv.zip` | no | Human Protein Atlas downloads (release not recorded in this repository) |
| `data/factors/9606.protein.aliases.v12.0.txt.gz`, `9606.protein.links.detailed.v12.0.txt.gz` | no | STRING v12.0 human downloads (taxon 9606), from string-db.org |
| `data/factors/omnipath_enzsub.tsv` | no | OmniPath enzyme-substrate table (phosphorylation rows are used); the manuscript records snapshots taken on 22 January and 28 September 2026, and the exact export command is not recorded here |
| `analysis/factor_test_results_pair.json`, `..._pairexperimental.json`, `..._pairexperimental_ctrl.json` | no | stored results of the contextual-evidence evaluation shown on the Methods and evaluation page; not in this repository and not deposited. The server fails at start-up without them. |
| `app/evidence/lookup_evidence.py` | (this repository) | included |
| `app/evidence/evidence.sqlite` (about 130 MB) | no | offline evidence database built from STRING, Human Protein Atlas and OmniPath; not included, and its build script is not part of this repository |
| `app/web/3Dmol-min.js` | no | 3Dmol.js (BSD-3-Clause), download from https://3dmol.csb.pitt.edu |
| `data/iso_canon_map.json` | no | built by `tests/build_iso_canon_map.py` (needs network access to UniProt) |
| `data/full_proteome/` | no | extended precomputed matrix (optional; available through the lab web server only) |
| `data/af_cache/`, `data/iso_cache/` | no | caches created at run time (writable) |

**Status.** With the items marked "no" supplied, the server starts and answers the Explore queries. This repository does not contain the scripts that produce `release.json`, `structure_confidence.npy`, the `sequence` column, `evidence.sqlite` or the `analysis/` result files, so a third party cannot yet rebuild the complete site from GitHub and the Figshare records alone. The repository is provided as the source of the web interface and its API; the model, checkpoints and the scoring workflow are in the Figshare records.

## Live scoring service contract
The app calls these endpoints (JSON over HTTP, same network, not exposed publicly): `GET /health`; `POST /score` (one kinase–site pair; substrate given as accession, sequence or structure); `POST /rank-kinases` (all kinases at one site); `POST /rank-sites` (all sites of a protein for one kinase). The service returns uncalibrated logits identical to the atlas for atlas-comparable inputs and enforces its own size and rate limits. The scoring service is not part of this repository.

## Running
```bash
python3 -m venv venv && . venv/bin/activate
pip install -r requirements.txt
export KINCROSS_HOME=/srv/kincross KINCROSS_SCORER_URL=http://127.0.0.1:8072
uvicorn app.main:app --host 127.0.0.1 --port 8062 --workers 1 --limit-concurrency 20
```
`deploy/kincross-web.service.example` (systemd) and `deploy/nginx.conf.example` (reverse proxy) are untested templates.
Health checks: `GET /api/release` (data loaded) and `GET /api/status` (scoring service reachable).

## Security and privacy notes
- The app has no user accounts. Per-address rate limits and security headers are built in; API schema pages are disabled. Put it behind a proxy with TLS if it is exposed beyond a trusted network, and review it for your environment first.
- In the scoring service (read from its source, version 5): uploaded structures are held only in a small in-memory cache and are not written to disk. Pasted sequences, sequences with substitutions, and proteins fetched by accession are embedded and written to a persistent cache (the sequence and its per-residue representation, keyed by a SHA-256 hash) that has no automatic expiry. State this in your privacy notice, or set a retention period, before accepting confidential sequences.
- The web server writes an access log (address, time, page, status); request bodies are not logged by the app.
- Keep the scoring service on an internal network only.

## Live scoring service
The scoring service is not part of this repository. From inspection of the lab's deployment it needs a CUDA GPU (an NVIDIA L40S was used), Python 3.11 with torch 2.6, transformers and h5py, the SaProt-650M (AF2) weights (about 5 GB, public), the Foldseek binary, the three checkpoints, the atlas embedding store (about 25 GB) and kinase domain tables. Its source currently contains lab-specific absolute paths and a default trusted-proxy address, so it must be made portable before release; it has not been run outside the lab.

## Check your installation
With the atlas files in place (scoring service not needed):
```bash
curl "http://127.0.0.1:8062/api/site?accession=P49841&site=S9&limit=3"
```
Expected (release `catalytic-domain-m12-v2-20261111-rc2`, tested in a clean virtual environment): ranking AKT1, AKT3, AKT2 with raw scores 5.65487, 5.65119 and 5.66077 and standardised scores 2.127, 2.079 and 1.962. The order follows the standardised score, not the raw score. With the scoring service, the Predict call CDK2 → TP53 S315 returned a logit of 2.8814 on the lab deployment.

## Tests
Scripts in `tests/` check isoform resolution, structure consistency, trimmed-structure scores and Find-sites scores against the atlas. They need the data above and a running scoring service (`KINCROSS_HOME`, `KINCROSS_SCORER_URL`, `KINCROSS_URL`). In a clean environment without the scoring service, only the app start-up and the Explore example above could be run.
