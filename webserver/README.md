# KinCROSS web server (front end)

Source code of the KinCROSS web resource (release 1.7.2): a FastAPI application and a single-page front end.

| Path | Content |
|---|---|
| `app/main.py` | API: Explore, Predict, evidence panels, structure-viewer back end, CSV export |
| `app/isomap.py` | Isoform-to-canonical residue mapping for transferred reference annotations |
| `app/evidence/lookup_evidence.py` | Offline reader for the evidence database (database not included) |
| `app/web/index.html`, `app/web/evaluation.html` | Front end and the Methods and evaluation page |
| `app/kinmeta.py` | Kinase-table helper (labels kinases without a family or group as `Unassigned`) |
| `tests/` | Validation scripts (isoform resolution, structure consistency, score checks); `tests/check_kinase_metadata.py` and `tests/validate_isoform_mapping.py` need no data or server |
| `DEPLOYMENT.md`, `deploy/` | How to set the server up: architecture, data layout, configuration, example systemd and nginx files |
| `KNOWN_LIMITATIONS.md`, `CHANGELOG.md` | Limitations and release history |

## Running it
See **`DEPLOYMENT.md`** for the architecture, required files and configuration (`KINCROSS_HOME`, `KINCROSS_SCORER_URL`). The atlas, evidence database and the live scoring service are **not included**, so the application cannot run end to end from this repository alone.
With them in place (tested with Python 3.10.12 on Linux x86-64; other versions untested):
```bash
python3 -m venv venv && . venv/bin/activate && pip install -r requirements.txt
export KINCROSS_HOME=/path/to/folder/containing/data   # see DEPLOYMENT.md
export KINCROSS_SCORER_URL=http://127.0.0.1:8072   # address of the live scoring service
uvicorn app.main:app --host 127.0.0.1 --port 8062
```
Expected layout next to `app/`: `data/atlas_rc2/candidate/`, `data/atlas_rc2/evidence_v1/`, `data/full_proteome/`, `data/factors/`, `analysis/`, `app/evidence/`. **The Figshare atlas does not by itself provide this layout**: `DEPLOYMENT.md` lists, file by file, what is deposited, what is missing and where each file comes from. The `tests/` scripts read `KINCROSS_HOME` (the folder that contains `app/` and `data/`).
