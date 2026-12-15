# KinCROSS web server (front end)

Source code of the KinCROSS web resource (release 1.7.1): a FastAPI application and a single-page front end.

| Path | Content |
|---|---|
| `app/main.py` | API: Explore, Predict, evidence panels, structure-viewer back end, CSV export |
| `app/isomap.py` | Isoform-to-canonical residue mapping for transferred reference annotations |
| `app/web/index.html`, `app/web/evaluation.html` | Front end and the Methods and evaluation page |
| `tests/` | Validation scripts (isoform resolution, structure consistency, score checks) |
| `KNOWN_LIMITATIONS.md`, `CHANGELOG.md` | Limitations and release history |

## Running it
The atlas, evidence database and the live scoring service are **not included** (not yet public), so the application cannot run end to end from this repository alone.
With them in place:
```bash
pip install -r requirements.txt
export KINCROSS_SCORER_URL=http://127.0.0.1:8072   # address of the live scoring service
uvicorn app.main:app --host 127.0.0.1 --port 8062
```
Expected layout next to `app/`: `data/atlas_rc2/candidate/`, `data/full_proteome/`, `data/factors/`, `app/evidence/`. The `tests/` scripts read `KINCROSS_HOME` (the folder that contains `app/` and `data/`).
