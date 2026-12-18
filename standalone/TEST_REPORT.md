# TEST_REPORT – KinCROSS standalone 1.0.0 (18 Dec 2026)

Test machine: MacBook, Apple M4, 16 GB, macOS 26.2 arm64, **CPU only**, Python 3.13.11 (fresh venv), torch 2.16.0, transformers 5.27.1, numpy 2.5.5, h5py 3.16.0 (`logs/install_test_macos_cpu.log`, `requirements-tested-macos-cpu.txt`).
The Mac has no GPU, SaProt weights, Foldseek or kinase embedding store, and nothing heavy was downloaded to it. The full pipeline was therefore validated on the lab GPU server (section 6), CPU and CUDA, in a new isolated folder (own venv; nothing existing modified; existing SaProt weights, Foldseek build `941cd33f…`, cached AlphaFold files and the embedding store were only read).

## 1. What was implemented (reused vs new)

| Part | Origin |
|---|---|
| Model classes `model.py` | byte-identical copy of the frozen code package file (sha256 `b2608f03…`, source hash f895d4a7… of the training script) |
| Embedding recipe `embed.py` (AlphaFold fetch, mmCIF→PDB, Foldseek 3Di, pLDDT<70 → `#`, SaProt last layer) | the portable scorer's `kincross_embed.py`, changed only to: take paths as arguments, explicit error codes, no server/lab paths, find Foldseek on PATH |
| Score aggregation, window (±50, zero padded), kinase domain slice (padded 604 + mask), residue checks | the portable scorer's logic, re-written as a library (`predictor.py`) |
| Checkpoint pinning (sha256) | as in the scorer, plus offline folder path, fetch from a download link with archive hash |
| NEW | CLI (`score`, `batch`, `embed`, `kinases`, `verify`, `fetch`, `doctor`, `atlas`), Python API, per-protein disk cache, kinase×site batching with GPU-OOM back-off, per-row error reporting, 14-fallback-kinase handling, optional web-style standardised score, sequence+structure input, tests |

Verified: the kinase window table (383 domain + 14 first-256) equals what the released scorer derives from the training script and the v2 extension – 397 kinases, 0 mismatches (`tools/validate_catalog_against_training_script.py`). No domain exceeds 604 residues (max exactly 604), so nothing is truncated.

## 2. What passed

`pytest`: 13 passed (`logs/pytest_macos_cpu.log`).

| Check | Result |
|---|---|
| Checkpoint sha256 of the 3 local checkpoints vs released values | all match (`kincross verify`) |
| Model + 3-seed aggregation vs the frozen reference `infer_embeddings.py`, 6 random kinase/site pairs | **max abs diff 0.0** (per-seed and ensemble), same CPU |
| Same inputs, torch 2.6.0 (version of the earlier GPU test) vs torch 2.16.0, 32 pairs | max per-seed diff 1.2e-6, ensemble 4.8e-7 logit |
| Single vs batched scoring of 15 pairs (batch size 4) | max diff < 1e-4 (test bound); embeddings reused, nothing recomputed |
| Atlas lookup AKT1 → P17535 S100 | 3.46618 (matches the verified value) |
| Atlas values vs web-scorer reference values (6 pairs, `tests/reference_cases.csv`) | max abs diff 7.2e-6, Spearman 1.0 (this compares two released sources, not this package) |
| 3Di masking rule (stand-in Foldseek that only reproduces the output format) | masked set = exactly {residues with mean B < 70.0}; 70.0 kept; experimental → no masking; amino acid upper / 3Di lower / `#` |
| mmCIF → PDB, author numbering, chain choice, wrong chain error | pass |
| Structure file positions: file numbering vs sequence numbering give identical score; mismatching sequence rejected | pass (random embeddings injected) |
| Error reporting: unknown kinase, residue mismatch, position 0 / beyond length / non-integer, non-S/T/Y, invalid characters, too short, too long, accession not cached & offline, no Foldseek, no SaProt weights, no checkpoint folder, damaged checkpoint, `cuda` requested without GPU, bad inputs | each returns the documented `error_code` and a plain message (13 cases in `test_error_reporting` + others) |
| Batch CSV with good and bad rows; `--zero-based`; `--kinases`; `ALL`; `--include-fallback` (397 rows); first-256 kinase flagged | pass |
| Clean install in a fresh venv (`pip install .`) and `kincross` entry point | pass |
| Python 3.10 grammar of all modules (`ast`, feature_version 3.10) | pass (not run on 3.10) |

**Caveat on the plumbing tests:** substrate and kinase embeddings in them are random numbers written into the cache. They test bookkeeping (windows, numbering, masks, validation, caching, batching), not biology or the SaProt/Foldseek steps.

## 3. Numerical agreement with verified scores – see section 6 (done on the GPU server)

Reference values: `tests/reference_cases.csv` (CDK2/TP53 S315 2.88140; GSK3B/P49841 S9 2.76201; AKT1/P49841 S9 5.65486; ATR/TP53 S15 4.19082 [first-256 kinase]; MAPK1/TP53 S15 3.79194; SRC/TP53 Y220 2.74659; AKT1/JUND S100 3.46618).
They require SaProt + Foldseek + AlphaFold downloads **and** kinase embeddings. `tests/run_reference_cases.py` runs them and prints max |diff| and Spearman; run it once on a GPU (or CPU) machine that has the SaProt weights and Foldseek. Expectation from the earlier portable-scorer test: ≤ 1.2e-5 logit when the kinase embeddings are the released ones; with kinase embeddings recomputed from today's AlphaFold models the difference is **unknown** (UNRESOLVED #1). Spearman across 6 reference pairs would be near 1 trivially; the meaningful number is the max abs difference.

## 4. Runtime and memory (this Mac, CPU, 4 threads)

| Measurement | Result | Status |
|---|---|---|
| Model step (3 seeds), batch 1 / 8 / 32 pairs, real model shape | 49 / 44 / 47 ms per pair (torch 2.16); 52 / 50 / 54 ms (torch 2.6); peak RSS 1.6 GiB | measured (random embeddings) |
| One site × 383 kinases via CLI, `--standardise`, cached random embeddings, incl. start-up | 17.7 s wall, peak RSS 1.9 GiB; 397 kinases: 18.2 s, 2.3 GiB | measured |
| SaProt-650M embedding of one protein, 100 / 300 / 600 / 1000 / 2000 residues | 0.2 / 0.4 / 1.0 / 1.5 / 3.4 s; peak RSS 2.7 / 2.8 / 2.9 / 3.1 / 3.5 GiB | **proxy**: ESM-2-650M-shaped model with random weights (same compute and memory, no download); not the real weights (`logs/saprot_cpu_proxy_random_weights_m4.txt`) |
| Foldseek, AlphaFold download | not measured | – |
| GPU VRAM / speed | measured on the server, section 6 | measured |

Hardware guidance (what is established vs estimated): RAM ≥ 8 GB for CPU use (3.5 GiB at 2,000 residues, plus 1.2 GB if all kinases are scored); disk: weights 2.6 GB + checkpoints 59 MB (+ atlas 660 MB optional) + cache ≈ 5 KB per residue per protein (all 397 kinases ≈ 1 GB measured with random lengths 300–700). A x86 laptop CPU will be several times slower than the M4 numbers (not measured).

## 6. End-to-end validation on the lab GPU server (18 Dec 2026)

Setup: CPU run in a fresh venv (torch 2.16.0+cpu, 16 threads); CUDA run through the server job scheduler (one NVIDIA H100 NVL) with torch 2.6.0+cu124. SaProt-650M (AF2) HF snapshot and Foldseek (`941cd33f…`) already on the server; AlphaFold files cached from Feb 2026 – their sha256 for P04637, P49841, P17535 equal the atlas `structure_sources.tsv` entries (so these are the very structures behind the atlas). Kinase embeddings: the released 397 extracted read-only from the full store (1.5 GiB) and, separately, recomputed by the package.

| Test | Result |
|---|---|
| 7 reference pairs (CDK2, GSK3B, AKT1, ATR [first-256], MAPK1, SRC; AKT1/JUND S100), CPU, released kinase embeddings | max abs diff vs web scorer **1.2e-5** logit (ATR); others ≤ 5.5e-6; Spearman 1.0 |
| same, kinase embeddings recomputed by the package | identical numbers (max 1.2e-5) |
| same, CUDA | max abs diff vs web scorer **4.3e-6** |
| vs released atlas (6 pairs in atlas) | max 7.2e-6 (CPU and GPU) |
| recomputed vs stored embeddings (3 substrates, 6 kinases + ATR, 2,644 residues) | max abs element diff 7.0e-6, min per-residue cosine 0.9999998 |
| CPU vs CUDA, 512 pairs | max diff 1.3e-6 logit |
| batch sizes 16…512 vs batch 16 (8,192 pairs) | max diff 1.0e-5 (batch size does not change scores beyond float noise) |

Speed and memory (H100 NVL, shared server, nice'd; throughput varied ±40 % between runs, so treat as order of magnitude):

| Item | Result |
|---|---|
| Foldseek 3Di | 0.05–0.11 s per protein (145–2,671 aa) |
| SaProt embedding (CUDA) | 0.022 / 0.033 / 0.065 / 0.128 / 0.176 s for 145 / 400 / 984 / 1,978 / 2,671 aa; peak VRAM 2.7 / 2.8 / 2.9 / 3.2 / 3.3 GiB |
| Model weights on GPU (3 seeds) | 61 MiB |
| Pair scoring, 8,192 pairs, batch 16 / 64 / 128 / 256 / 512 | 975 / 1,191 / 715 / 795 / 767 pairs/s; peak VRAM 4.2 / 5.6 / 7.5 / 11.1 / 18.5 GiB; no out-of-memory back-offs. **Default 64 is the best setting; larger batches use more memory without gain.** |
| 69 TP53 sites × 383 kinases = 26,427 pairs, batch 128 | 37 s (714 pairs/s) |
| Same pairs, CPU (16 threads) | 16–21 pairs/s → ≈ 55× slower than GPU |
| Host RAM (peak) | 4.0 GiB for the above (15 GiB before windows were built per chunk instead of all at once; fixed) |
| Disk used on the server by the test folder | 3.1 GiB (venv, 1.5 GiB kinase file, caches) |

One earlier GPU run (before moving kinase tensors to the GPU) gave 211–660 pairs/s: the change is in the package (`predictor.py`). The remaining cost is the model itself (full attention weights are kept, as in the released code); TF32/half precision were deliberately not enabled because they change scores.

## 5. Limitations

* Kinase embeddings are recomputed by the package unless you supply the released file (not deposited). With the Feb 2026 AlphaFold files they reproduce the stored ones to 7e-6; with today's AlphaFold DB models they may differ (not tested).
* SaProt weights (2.6 GB), Foldseek and (first use) AlphaFold/UniProt downloads are required for any protein not already cached; AlphaFold DB models change between releases, so new embeddings can differ slightly from the atlas ones (atlas used a Feb 2026 download; the training-time release was not recorded).
* Length: 15–5,700 residues; AlphaFold DB single-file models only ≤ 2,700 residues (longer → give a structure). The substrate window is ±50 residues, zero-padded at the ends; the kinase input is the catalytic domain (≤ 604) or, for 14 kinases, the first 256 residues. Sites within 50 residues of a terminus see zero padding exactly as in training.
* Sequence-only scores are not comparable with atlas scores (median shift 0.35 logit, up to 2.4 in the web-server test). A pasted sequence identical to an atlas protein is NOT matched to the stored atlas embedding here (it is sequence-only); use the accession.
* One protein per SaProt pass (no padding batches) to keep numbers identical to the release; GPU speed-up therefore comes from caching and pair batching, not protein batching.
* Determinism: CPU torch 2.6 vs 2.16 agree to 1.2e-6 logit; CPU vs H100 to 1.3e-6; other GPU models not tested.
* Checkpoints are pickles (loaded only after sha256 verification).
* Executed: macOS arm64 / Python 3.13 (CPU) and Linux x86-64 / Python 3.12 (CPU and one H100). Windows, Python 3.10–3.11, other GPUs not tested. Real-weight SaProt on the Mac was not run; the Mac CPU SaProt numbers above are a proxy.
