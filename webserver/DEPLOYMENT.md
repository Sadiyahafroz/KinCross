# Deploying the KinCROSS web server

The web server is a **front end**. It needs (1) the precomputed atlas files, (2) an offline evidence resource and (3) a separate **live scoring service** that runs the three KinCROSS checkpoints on a GPU. None of these is included in this repository yet (planned for release with the publication). This document describes how the pieces fit so that the server can be set up once they are available.

## Architecture
```
browser ──► reverse proxy (optional) ──► this app (uvicorn, port 8062)
                                            ├─ reads atlas / evidence files from KINCROSS_HOME
                                            └─ calls the live scoring service (KINCROSS_SCORER_URL)
live scoring service ──► KinCROSS checkpoints, SaProt embeddings, AlphaFold structure retrieval
```
Precomputed Explore results work without the scoring service; Predict and live rankings need it.

## Requirements
Python 3.10 or newer; the pinned packages in `requirements.txt`; enough RAM for the memory-mapped atlas arrays (not benchmarked); outbound HTTPS to `alphafold.ebi.ac.uk` and `rest.uniprot.org` (structure viewer and isoform checks). A GPU is needed only by the scoring service, not by this app.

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
| `app/evidence/` | offline evidence lookup module and database (`lookup_evidence.py`, `evidence.sqlite`) |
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
- Pasted sequences and uploaded structures are processed temporarily, but a numerical representation of each new protein and its sequence are cached without automatic expiry by the scoring service. State this in your privacy notice and do not accept confidential sequences unless that is acceptable.
- The web server writes an access log (address, time, page, status); request bodies are not logged by the app.
- Keep the scoring service on an internal network only.

## Tests
Scripts in `tests/` check isoform resolution, structure consistency, trimmed-structure scores and Find-sites scores against the atlas. They need the data above and a running scoring service (`KINCROSS_HOME`, `KINCROSS_SCORER_URL`).
