# Deploying the KinCROSS web server

The web server is a **front end**. It needs (1) the precomputed atlas files, (2) an offline evidence resource and (3) a separate **live scoring service** that runs the three KinCROSS checkpoints on a GPU. None of these is included in this repository (the atlas and checkpoints are to be released through Zenodo with the publication). The evidence reader `app/evidence/lookup_evidence.py` is included, but not its database.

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
| Path | Content |
|---|---|
| `data/atlas_rc2/candidate/` | `kinases.tsv`, `sites.tsv`, `scores.npy` (kinases × sites), `kinase_mean.npy`, `release.json`, `structure_sources.tsv` |
| `data/atlas_rc2/evidence_v1/` | `structure_confidence.npy` (per-site pLDDT) |
| `data/full_proteome/` | extended precomputed matrix (optional; enables the extended atlas) |
| `data/factors/` | STRING links/aliases (v12.0), Human Protein Atlas subcellular location and consensus RNA expression, OmniPath enzyme–substrate table |
| `data/iso_canon_map.json` | UniProt entries whose isoform 1 is not canonical (built by `tests/build_iso_canon_map.py`) |
| `app/evidence/` | `lookup_evidence.py` (included) and `evidence.sqlite` (about 130 MB, built from STRING, Human Protein Atlas and OmniPath; not included) |
| `app/web/3Dmol-min.js` | 3Dmol.js viewer library (third-party; download it, it is not included) |
| `analysis/factor_test_results_pair*.json` | stored contextual-evidence evaluation results shown on the Methods and evaluation page |
| `data/af_cache/`, `data/iso_cache/` | caches created at run time (writable) |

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
