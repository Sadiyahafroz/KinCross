"""Test fixtures. Tests that need the real checkpoints read KINCROSS_CHECKPOINTS; tests that compare with the frozen reference code
read KINCROSS_REFERENCE_CODE (folder `kincross/` of the released code package). Both are skipped if unset."""
import os, stat, textwrap
from pathlib import Path
import numpy as np, pytest

CK = os.environ.get("KINCROSS_CHECKPOINTS")
REF = os.environ.get("KINCROSS_REFERENCE_CODE")
needs_ck = pytest.mark.skipif(not CK, reason="set KINCROSS_CHECKPOINTS to the released checkpoint folder")
needs_ref = pytest.mark.skipif(not (CK and REF), reason="set KINCROSS_CHECKPOINTS and KINCROSS_REFERENCE_CODE")

SEQ = "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQGSYGFRLGFLHSGTAKSVTCTYSPALNKMFCQLAKTCPVQLWVDSTPPPGTRVRAMAIYKQSQHMTEVVRRCPHHERC"


@pytest.fixture(scope="session")
def fake_foldseek(tmp_path_factory):
    """Stand-in for `foldseek structureto3didescriptor`: reads a PDB file and writes name<TAB>sequence<TAB>3Di where the 3Di string is
    a deterministic function of the residue index (letters 'ACDEF...'). Only used to test the plumbing (chain handling, masking, numbering)."""
    p = tmp_path_factory.mktemp("fs") / "foldseek"
    p.write_text(textwrap.dedent('''\
        #!/usr/bin/env python3
        import sys
        a = [x for x in sys.argv[1:] if not x.startswith("-") and x not in ("1",)]
        pdb, out = a[-2], a[-1]
        three = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
        chains = {}
        for l in open(pdb):
            if l.startswith("ATOM") and l[12:16].strip() == "CA":
                chains.setdefault(l[21], []).append(three[l[17:20]])
        import os
        name = os.path.basename(pdb)
        with open(out, "w") as f:
            for c, s in chains.items():
                f.write(f"{name}_{c}\\t{''.join(s)}\\t{''.join('DPVLQ'[i % 5] for i in range(len(s)))}\\n")
        '''))
    p.chmod(p.stat().st_mode | stat.S_IEXEC)
    return str(p)


ONE = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS",
       "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}


def make_pdb(seq, plddt, chain="A", start=1):
    """Minimal PDB: one CA per residue, B-factor = given pLDDT."""
    lines = []
    for i, (aa, b) in enumerate(zip(seq, plddt)):
        lines.append(f"ATOM  {i + 1:5d}  CA  {ONE[aa]} {chain}{start + i:4d}    {i * 3.8:8.3f}{0:8.3f}{0:8.3f}{1.0:6.2f}{b:6.2f}           C")
    return "\n".join(lines) + "\nEND\n"
