# KinCROSS web server (front end)

Source code of the KinCROSS web resource for kinase–substrate compatibility prediction (release 1.7.1).
KinCROSS estimates the molecular compatibility between a human protein kinase and a candidate phosphorylation site. Scores are uncalibrated and are not phosphorylation probabilities.

**Manuscript:** Afroz S, Ray A. KinCROSS: cross-attention modelling of kinase-family specificity and phosphosite recognition breadth. In preparation. A full citation and DOI will be added on publication.

## What is in this repository
| Path | Content |
|---|---|
| `app/main.py` | FastAPI application: Explore, Predict, evidence panels, structure viewer back end, CSV exports |
| `app/isomap.py` | Isoform-to-canonical residue mapping used for transferred reference annotations |
| `app/web/index.html` | Single-page front end (Home, Explore, Predict, Help, About, Contact) |
| `app/web/evaluation.html` | Methods and evaluation page |
| `tests/` | Validation scripts used for isoform resolution, structure consistency and score checks |
| `docs/KNOWN_LIMITATIONS.md` | Documented limitations |

## What is not in this repository
The prediction atlas, the extended prediction matrix, model checkpoints, the evidence database and the live scoring service are **not included** and are not yet publicly available. They are planned to be released with the publication. Without them the application cannot run end to end; the code is provided for transparency.

## Running (requires the data above)
```
pip install -r requirements.txt
export KINCROSS_SCORER_URL=http://127.0.0.1:8072   # address of the live scoring service
uvicorn app.main:app --host 127.0.0.1 --port 8062
```
Expected layout next to `app/`: `data/atlas_rc2/candidate/` (atlas tables), `data/full_proteome/`, `data/factors/`, `app/evidence/`.

## Contact
Ray Lab, Department of Computational Biology, IIIT-Delhi. See the Contact page of the web resource.

## License
MIT (see `LICENSE`). This covers the code in this repository only. It does not cover the prediction atlas, model checkpoints or other data, whose terms will be given when they are released.
