#!/usr/bin/env bash
# One kinase, one site (UniProt accession -> AlphaFold model is downloaded and embedded once, then cached)
kincross score --kinase CDK2 --substrate P04637 --position 315 --residue S --checkpoints ./checkpoints --saprot ./SaProt_650M_AF2
# One site against all 383 manuscript-atlas kinases (add --include-fallback for the 14 first-256 kinases), CSV out, with the optional standardised score
kincross score --kinase ALL --substrate P04637 --position 15 --standardise --out tp53_s15_all_kinases.csv --checkpoints ./checkpoints --saprot ./SaProt_650M_AF2
# Your own sequence plus a structure file (PDB or mmCIF, chain B); positions are 1-based indices of the sequence
kincross score --kinase AKT1 --sequence "$(cat my_protein.fasta)" --structure my_protein.cif --chain B --position 120 --checkpoints ./checkpoints --saprot ./SaProt_650M_AF2
