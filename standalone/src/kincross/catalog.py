"""Supported kinases: 397 = 383 catalytic-domain kinases (the manuscript atlas) + 14 kinases without an annotated
catalytic domain, for which the released model reads the first 256 residues of the protein (web-server only)."""
import csv, difflib, re
from importlib import resources
from .errors import KinCROSSError

ACC_RE = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]{1,3})?$")
GENE_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9\-\._]{0,24}$")


def _read(name):
    with resources.files("kincross.data").joinpath(name).open("r", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class Catalog:
    def __init__(self):
        rows = _read("kinases.tsv")
        self.by_acc = {r["accession"]: r for r in rows}
        self.by_gene = {}
        for r in rows:
            self.by_gene.setdefault(r["gene"].upper(), r["accession"])
        self.atlas_mean = {r["accession"]: float(r["atlas_mean_logit"]) for r in _read("kinase_atlas_mean.tsv")}

    def accessions(self, include_fallback=False):
        return [a for a, r in self.by_acc.items() if include_fallback or r["input"] == "domain"]

    def resolve(self, name):
        k = str(name).strip()
        u = k.upper()
        if u in self.by_acc:
            return self.by_acc[u]
        if u in self.by_gene:
            return self.by_acc[self.by_gene[u]]
        near = difflib.get_close_matches(u, list(self.by_gene) + list(self.by_acc), n=3, cutoff=0.6)
        raise KinCROSSError("UNKNOWN_KINASE", f"kinase '{k[:40]}' is not one of the {len(self.by_acc)} supported kinases "
                            "(use a UniProt accession or HGNC gene symbol; `kincross kinases` lists them)"
                            + (f"; did you mean: {', '.join(near)}?" if near else ""))

    @staticmethod
    def window(row):
        """(start0, end_exclusive) slice of the full-length per-residue embedding that the model sees."""
        return int(row["start_1based"]) - 1, int(row["used_end_1based"])
