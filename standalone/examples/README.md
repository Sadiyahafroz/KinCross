# Examples

* `batch_input.csv` - input format. Columns: `position` (1-based, required); `substrate` (UniProt accession or gene symbol), `sequence` or `structure` (one of them);
  `kinase` (accession/gene; empty or `ALL` = use `--kinases` / `--all-kinases`); optional `residue` (S/T/Y check), `chain`, `structure_kind`, `tag`.
* `example_error_output.csv` - REAL output of `kincross batch examples/batch_input.csv ... --offline` run on a machine with checkpoints but an empty embedding cache and no network:
  it shows how every failure is reported row by row (`status`, `error_code`, `error`) instead of stopping the run.
* `expected_scores_reference.csv` - verified reference scores (released web scorer / released atlas) that a correctly set-up installation should reproduce
  (`python tests/run_reference_cases.py ...`). These are NOT outputs of this package; this package could not compute them on the Mac used for testing (see TEST_REPORT.md).
* `single.sh` - one-pair and one-site-against-all-kinases command lines.
