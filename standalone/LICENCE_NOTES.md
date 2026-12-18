# LICENCE_NOTES – third-party components

| Component | Role | Licence | Bundled? |
|---|---|---|---|
| KinCROSS code (this package) | – | MIT (same as the Figshare software record, DOI 10.6084/m9.figshare.35398948) | yes |
| `model.py` | frozen model classes from the KinCROSS code package | MIT (authors' own) | yes |
| KinCROSS checkpoints | model weights | Figshare dataset record, DOI 10.6084/m9.figshare.35398567; CC-BY-4.0 (as stated in the record README) | **no** – fetched from the dataset record / user-supplied |
| KinCROSS atlas | optional lookups | same record, CC-BY-4.0 | no |
| `data/kinases.tsv`, `data/kinase_atlas_mean.tsv` | 397-kinase window table; per-kinase atlas mean (derived from our own atlas `kinase_mean.npy`) | ours (MIT / CC-BY) | yes (tiny). The accession/gene/group/family fields originate from UniProt annotation (CC-BY-4.0) – cite UniProt |
| SaProt-650M (AF2) weights (westlake-repl) | protein language model | **MIT** – verified 18 Dec 2026 in the model card (`license: mit`) of the weights copy used here, in the SaProt repository `LICENSE`, and on the Hugging Face page; redistribution of derived embeddings is permitted, cite Su et al., ICLR 2024 | **no** – user downloads |
| Kinase embeddings file (in the dataset record) | SaProt outputs on AlphaFold models | derived: MIT (SaProt) + CC-BY-4.0 (AlphaFold DB); released under CC-BY-4.0 with attribution to both | no (separate file in the dataset record) |
| Foldseek (steineggerlab) | 3Di tokens | GPL-3.0 | **no** – user installs; we only call it as an external program |
| AlphaFold Protein Structure Database models | structure input | CC-BY-4.0 (EMBL-EBI/DeepMind) – attribute when sharing structures or derived embeddings | no (downloaded at run time; cache stays on the user's disk) |
| UniProt (sequences, gene lookup) | accession/gene resolution | CC-BY-4.0 | no (queried at run time) |
| PyTorch, Hugging Face transformers/huggingface_hub, h5py, NumPy | runtime | BSD-3 / Apache-2.0 / BSD / BSD | no (pip installs) |
| Kinase Library, Phosformer-ST, DeepKinZero, KinasePhos, KinoPlex, AFK | comparison tools in the paper | various | **not used, not bundled, no scores included** |
| Training/validation tables (OmniPath-derived) | – | restricted redistribution | **not included** |

Notes: (1) `tests/reference_cases.csv` contains scores produced by our own released model only. (2) The package never writes AlphaFold structures or embeddings anywhere except the user's cache folder. (3) The kinase embeddings file in the dataset record is derived from SaProt weights and AlphaFold models; keep the attribution to both when you share it. (4) Licences of third-party components are as stated by their providers on the date shown; check the provider's current terms before redistributing.
