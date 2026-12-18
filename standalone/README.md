# KinCROSS standalone

Run the released KinCROSS model (3-seed ensemble, release `catalytic-domain-m12-v2-20261111-rc2`) on your own computer: score a kinase against a phosphosite, score a table of sites,
or rank all kinases for one site, for proteins in the atlas **or any new protein**. Nothing here retrains or changes the model; the model code, checkpoints and the
SaProt-650M + Foldseek 3Di input recipe are the released ones. Not a statement that a kinase phosphorylates a site: scores are uncalibrated compatibility logits.

## What you need

| Item | Where from | Size |
|---|---|---|
| This package | `pip install .` (Python 3.10+) | small |
| 3 checkpoints (`seed42/43/44/best_model.pt`) | Zenodo dataset record 10.5281/zenodo.24387961 (file `KinCROSS_checkpoints.tar.gz`; restricted during review, public after release) | 59 MB |
| SaProt-650M (AF2) weights | `huggingface-cli download westlake-repl/SaProt_650M_AF2 --local-dir SaProt_650M_AF2` | 2.6 GB |
| Foldseek | `conda install -c conda-forge -c bioconda foldseek` or the release binaries at github.com/steineggerlab/foldseek | ~100 MB |
| Internet (first use only) | `alphafold.ebi.ac.uk`, `rest.uniprot.org` (not needed if you give structures yourself or everything is cached) | |
| Optional (recommended for exact reproduction): released kinase embeddings `KinCROSS_kinase_embeddings.h5` | Zenodo dataset record once added (`kincross fetch kinase-embeddings --dest .`); otherwise computed from AlphaFold on first use | 1.6 GB |
| Optional: released atlas (for `kincross atlas`) | Zenodo `KinCROSS_atlas.tar.gz` | 660 MB |

```bash
python -m venv kc && source kc/bin/activate
pip install .                      # or: pip install -r requirements.txt && pip install --no-deps .
kincross fetch checkpoints --dest ./kincross_data        # after the Zenodo record is public; checks sha256, then unpacks
#   offline / before release: unpack the archive yourself and pass  --checkpoints <folder with seed42/ seed43/ seed44/>
kincross verify --checkpoints ./kincross_data/checkpoints
kincross doctor --checkpoints ./kincross_data/checkpoints --saprot ./SaProt_650M_AF2    # tells you what is still missing
```

Checkpoints are PyTorch pickles. They are loaded only after their sha256 matches the released values (`5f773073…`, `b8ca6304…`, `b3f39369…`); never point `--checkpoints` at files you did not download from the record.

## Use

```bash
# 1. one kinase, one site (1-based position; --residue is an optional check)
kincross score --kinase CDK2 --substrate P04637 --position 315 --residue S --checkpoints CK --saprot SAPROT
# 2. one site against all 383 manuscript-atlas kinases (CSV); --include-fallback adds the 14 first-256 kinases; --standardise adds z_standardised
kincross score --kinase ALL --substrate P04637 --position 15 --out tp53_s15.csv --checkpoints CK --saprot SAPROT
# 3. many sites from a CSV, selected kinases (or a `kinase` column, or --all-kinases)
kincross batch examples/batch_input.csv out.csv --kinases CDK2,GSK3B --checkpoints CK --saprot SAPROT
# 4. a protein of your own: sequence only (flagged, no structure) / sequence + PDB or mmCIF / structure alone
kincross score --kinase AKT1 --sequence MKT... --position 120 ...
kincross score --kinase AKT1 --sequence MKT... --structure model.cif --chain B --position 120 ...
kincross score --kinase AKT1 --structure model.pdb --structure-kind experimental --position 1042 ...   # position = residue number in the file
# 5. fill the cache first, then work offline
kincross embed --substrates P04637,P49841 --all-kinases ... ;   kincross batch ... --offline
```

Python:

```python
from kincross import KinCROSS, Request
kc = KinCROSS(checkpoints="kincross_data/checkpoints", saprot="SaProt_650M_AF2", cache_dir="kc_cache")   # device="auto"
kc.score("CDK2", "P04637", 315, residue="S")["logit"]                       # one pair (raises KinCROSSError on bad input)
rows = kc.score_many([Request("CDK2", 315, "P04637"), Request("GSK3B", 9, "P49841")])   # batch; failed rows carry status="error"
kc.score_all_kinases("P04637", 15)                                           # list of 383 dicts
```

Settings can also be given as environment variables: `KINCROSS_CHECKPOINTS`, `KINCROSS_SAPROT_WEIGHTS`, `KINCROSS_FOLDSEEK`, `KINCROSS_CACHE`.

## What is output

Columns (CSV): `status`, `error_code`, `error`, kinase (accession, gene, `kinase_input` = `domain` or `first256_fallback`), substrate accession, `position`, `residue`, `motif` (−7…+7 around the site),
**`logit`**, `prob_mean`, `seed_logit_42/43/44`, `z_standardised` (only with `--standardise`), `site_plddt`, `embedding_mode`, `kinase_embedding_source`, `notes`.

* **`logit` is the released score** – the same quantity as the atlas and the web server: `logit( mean over the 3 seeds of sigmoid(seed logit) )`, with the mean probability clipped to [1e-7, 1−1e-7]. `prob_mean` is that mean probability. Neither is a calibrated probability of phosphorylation.
* **`z_standardised`** (optional) is the *web-server* standardised score, **not** the manuscript's within-kinase z: for each site, c_k = logit_k − μ_k (μ_k = the kinase's mean over the 464,604 atlas sites, shipped in `data/kinase_atlas_mean.tsv`), then z_k = (c_k − mean c)/SD c (population SD) across the kinases scored at that site *in the same call*. It needs ≥ 3 kinases with an atlas mean (so it is empty for the 14 fallback kinases and for single pairs) and changes when the kinase set changes.
* **Positions are 1-based** in input and output (atlas and web API). The training sources were 0-based; use `--zero-based` if your table is 0-based. With a structure file and no sequence, `position` is the residue number written in the file.

## The 383 vs 397 kinases

The manuscript atlas has 383 kinases that have a catalytic-domain annotation; the model reads that domain (≤ 604 residues). The web server also scores 14 kinases without an annotated domain (ATM, ATR, BAZ1B, BCR, CHKA, FAM20C, KALRN, MASTL, MTOR, PIK3CA, PIK3CG, PRKDC, SMG1, TRIO), for which the released input is the **first 256 residues** of the protein. Here: `ALL` / `--all-kinases` = the 383; the 14 are scored when named explicitly or with `--include-fallback`, every such row says so in `notes` and `kinase_input`, they have no atlas row and no μ_k. 

## New substrate proteins: what the model is fed

1. **Structure source** (in order of what you give): a UniProt accession (isoforms like `P04637-2` allowed; gene symbols are resolved to the reviewed human entry) → the *current* AlphaFold DB model is downloaded; or your own PDB/mmCIF file (`--structure`, `--chain`); or a bare sequence.
2. **3Di tokens**: `foldseek structureto3didescriptor` gives one 3Di letter per residue that has a Cα atom.
3. **Masking rule (exact)**: for `--structure-kind predicted` (default, and always for AlphaFold downloads) each residue's confidence is the *mean B-factor of all its atoms* (= pLDDT in AlphaFold files); if it is **strictly below 70.0** its 3Di token is replaced by `#` (exactly 70.0 is kept). For `experimental` structures nothing is masked.
4. **SaProt input**: per residue amino-acid letter (upper case) + 3Di letter (lower case), e.g. `Mp Ev …`, masked residues `A#`. SaProt-650M (AF2), last hidden layer, `<cls>`/`<eos>` removed → L × 1280 (float32), one protein per forward pass.
5. **Model input**: a 101-residue window (site ±50, zero-padded beyond the protein ends) of that embedding, and the kinase's catalytic-domain slice (padded to 604, with a mask).
6. **No structure**: a bare sequence (or `--sequence-only-fallback` for an accession without an AlphaFold model) is embedded with all 3Di tokens `#`. It is accepted but flagged `sequence_only` – in the web-server test it shifted logits by a median 0.35 (90 % within 1.1, max 2.4) and one atlas protein by 0.59 – so do not compare it with atlas values. `--require-structure` turns this into an error (`STRUCTURE_NOT_FOUND`).
7. Sequence **and** structure: the sequence must equal the chain's residues (checked, else `STRUCTURE_UNREADABLE`); positions then count along your sequence.
8. Variants: not offered here (the web-server substitution option was flagged experimental and not validated). Paste the mutant sequence together with a structure instead.

Length limits: 15–5,700 residues (SaProt cost grows with length; the atlas's longest protein is 5,656). AlphaFold DB has single-file models only up to 2,700 residues, so longer proteins need your own structure file.

## Recommended configuration: a CUDA GPU

Use a GPU whenever you score more than a handful of sites (`--device auto` picks it). Measured on an NVIDIA H100 NVL (torch 2.6.0+cu124): a protein is embedded in 0.02–0.18 s (145–2,671 residues) and ~1,000 kinase-site pairs are scored per second (default batch 64), versus 16–21 pairs/s on 16 CPU threads. One site against all 383 kinases takes well under a second once the protein is cached; peak GPU memory 2.7–3.3 GiB for SaProt, ~5.6 GiB at batch 64 and 18.5 GiB at batch 512 (use `--batch-size` to trade memory for speed; larger is not faster). CPU gives the same scores (max difference 1.3e-6 logit) and remains fully supported.
Offline use: `--structure-dir <folder of AlphaFold files named ACCESSION.pdb>` makes the package use your own AlphaFold files before trying any download.

## Speed, caching, hardware (details and measurements: TEST_REPORT.md)

* Every protein is embedded **once** and stored in the cache (`~/.cache/kincross/embeddings/<key>.npy`, ≈ 5 KB per residue; kinases ≈ 1 GB for all 397). Many sites/kinases on the same protein reuse it; new sites on cached proteins need no SaProt/Foldseek/network at all.
* Kinase×site pairs are scored in batches (64 on GPU, 8 on CPU; `--batch-size`). If the GPU runs out of memory the batch is halved automatically; if one pair does not fit you get `GPU_MEMORY`.
* CPU works: the model step costs ≈ 50 ms per pair on an Apple M4 CPU; SaProt on that CPU took ~1 s for 600 residues in a random-weight size proxy (not measured with the real weights – see TEST_REPORT.md); slower x86 CPUs will be several times slower.
* The first run for a new kinase computes its embedding from its AlphaFold model (see UNRESOLVED.md: those are not guaranteed to be bit-identical to the embeddings used for the atlas).

## Errors you may see (`error_code`)

`UNKNOWN_KINASE`, `RESIDUE_MISMATCH`, `INVALID_POSITION`, `NOT_STY`, `INVALID_SEQUENCE`, `UNSUPPORTED_LENGTH`, `STRUCTURE_NOT_FOUND`, `STRUCTURE_UNREADABLE`, `NETWORK_ERROR`, `MISSING_DEPENDENCY` (Foldseek / SaProt weights), `CHECKPOINT_UNAVAILABLE`, `CHECKPOINT_HASH_MISMATCH`, `GPU_MEMORY`, `INVALID_INPUT`. In batch mode a bad row never stops the run: it is written with its code and a plain-language message (`examples/example_error_output.csv`); exit code 2 if nothing was scored.

## Check your installation

```bash
pip install pytest && KINCROSS_CHECKPOINTS=<ckpt folder> pytest tests                # no SaProt/Foldseek needed
python tests/run_reference_cases.py --checkpoints CK --saprot SAPROT [--kinase-embeddings FILE]   # end to end vs verified scores
kincross atlas --atlas <unpacked atlas folder> --kinase AKT1 --substrate P17535 --position 100       # -> 3.46618
```

## Citing and attribution

If you use KinCROSS, please cite: Afroz, S. & Ray, A. *Contextual protein modelling reveals the multiscale organisation of kinase–substrate compatibility.* Manuscript in preparation. Data and checkpoints: Zenodo 10.5281/zenodo.24387961; code: 10.5281/zenodo.24387994.
The pipeline relies on, and you should also cite, SaProt (Su et al., ICLR 2024; MIT licence), Foldseek (van Kempen et al., Nat Biotechnol 2024), the AlphaFold Protein Structure Database (Jumper et al., Nature 2021; Varadi et al., Nucleic Acids Res 2022; CC-BY-4.0) and UniProt (CC-BY-4.0).

## Verify the download

`SHA256SUMS.txt` next to the zip lists its sha256 (`shasum -a 256 -c SHA256SUMS.txt`). Checkpoints and the optional kinase-embedding file are checked against pinned sha256 values by `kincross verify` / `kincross fetch`.

Licence: MIT (code). Third-party components and data: see LICENCE_NOTES.md.
