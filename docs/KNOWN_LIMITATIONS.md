# Known limitations

* Scores are uncalibrated compatibility scores, not probabilities of phosphorylation.
* The model does not reliably identify the exact responsible kinase at a site (recorded kinase ranked first in 0.97% of 2,694 benchmark queries versus 8.33% by chance). Family-level attribution has not been established. See the Methods and evaluation page (`app/web/evaluation.html`).
* The Explore standardised score (kinase-mean-centred, then z-scored across kinases at a site) is not the within-kinase z-score used in the manuscript.
* Structures come from the AlphaFold Protein Structure Database. Live retrieval uses the version the database reports, so a displayed structure can differ from the cached model input unless the viewer states that it is identical to the atlas file.
* Sequence-only, uploaded-structure and variant predictions may differ from atlas scores and are marked as not atlas-comparable; variant scores are experimental and not validated.
* Isoforms without an AlphaFold model cannot be scored from a structure; sequence-only prediction is offered instead.
* Structure viewers exist on the Explore site page only.
* The contextual-evidence evaluation is a post-hoc analysis, not a preregistered or independent benchmark.
