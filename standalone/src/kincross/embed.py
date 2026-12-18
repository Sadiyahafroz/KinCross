"""On-the-fly SaProt-650M embeddings for the KinCROSS live scorer.

Faithful re-implementation of the atlas embedding recipe (saprot_embed_official.py + utils/foldseek_util.get_struc_seq):
  AlphaFold PDB -> Foldseek 3Di tokens -> mask residues with pLDDT < 70 as '#' -> interleave 'A'+'a' ... (aa upper, 3Di lower)
  -> SaProt_650M_AF2 -> last hidden layer, <cls>/<eos> removed -> (L, 1280) float32.
Sequence-only fallback: every 3Di token is '#' (SaProt's own "no structure" token). Always flagged by the caller.
Read-only use of the lab's existing Foldseek binary and SaProt weights."""
import os, re, json, shutil, subprocess, tempfile, urllib.request, urllib.error
import numpy as np
from .errors import EmbedError   # same (status, message) signature as the portable scorer, plus a machine-readable code

UA = {"User-Agent": "kincross-standalone/1.0 (academic research)"}
PLDDT_CUT = 70.0      # residues with mean B-factor (= pLDDT in AlphaFold files) strictly below this get the '#' (masked) 3Di token
AA20 = set("ACDEFGHIKLMNPQRSTVWY")
MAX_LEN = 5700        # longest protein in the atlas embedding store is 5,656 aa
MIN_LEN = 15
MAX_LEN_AF = 2700     # AlphaFold DB stores single-file models only up to 2,700 aa


def _http_get(url, timeout=30):
    req = urllib.request.Request(url, headers=UA)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.read()
    except urllib.error.HTTPError as e:
        raise EmbedError(404 if e.code == 404 else 502, f"remote service returned HTTP {e.code} for {url.split('/')[2]}")
    except Exception as e:
        raise EmbedError(504, f"could not reach {url.split('/')[2]} ({type(e).__name__}); try again later")


def fetch_alphafold_pdb(acc):
    """Latest AlphaFold DB model for the canonical entry AF-<acc>-F1. Returns (pdb_text, meta)."""
    base, _, iso = acc.partition("-")
    entry_id = f"AF-{base}-F1" if not iso else f"AF-{base}-{iso}-F1"
    try:
        raw = _http_get(f"https://alphafold.ebi.ac.uk/api/prediction/{base}")
    except EmbedError as e:
        if e.status == 404:
            raise EmbedError(404, f"no AlphaFold model found for accession {acc}; check the accession, or paste the sequence for a sequence-only (lower-confidence) score")
        raise
    try:
        entries = json.loads(raw)
    except Exception:
        raise EmbedError(502, "AlphaFold DB returned an unreadable answer")
    ent = next((e for e in entries if e.get("entryId") == entry_id), None)
    if ent is None:
        raise EmbedError(404, f"no single-file AlphaFold model for {acc} (very long proteins >2,700 aa are split into fragments, and some isoforms have no model); "
                              f"upload a structure file, or paste the sequence for a sequence-only (lower-confidence) score")
    pdb = _http_get(ent["pdbUrl"], timeout=60).decode()
    meta = {"alphafold_entry": ent["entryId"], "alphafold_version": ent.get("latestVersion"), "model_created": ent.get("modelCreatedDate")}
    return pdb, meta


THREE = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K",
         "MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V","MSE":"M",
         # common modified residues that Foldseek also reads
         "SEP":"S","TPO":"T","PTR":"Y","CSO":"C","HYP":"P","MLY":"K","M3L":"K","KCX":"K","CME":"C","ALY":"K","LLP":"K","PCA":"Q","FME":"M","CSD":"C","OCS":"C","SMC":"C","MEN":"N"}


def parse_chain(pdb_text, chain):
    """Residues of one chain (first model, ATOM records, alt-loc A/blank) in file order.
    Returns list of (resnum_with_icode, aa, mean_bfactor, has_CA)."""
    res, order = {}, []
    for ln in pdb_text.splitlines():
        if ln.startswith("ENDMDL"):
            break
        if (ln.startswith("ATOM") or (ln.startswith("HETATM") and ln[17:20] in THREE)) and len(ln) >= 66 and ln[21] == chain and ln[16] in " A":
            key = ln[22:27]
            if key not in res:
                res[key] = [ln[17:20], [], False]; order.append(key)
            res[key][1].append(float(ln[60:66]))
            if ln[12:16].strip() == "CA":
                res[key][2] = True
    return [(k.strip(), THREE.get(res[k][0], "X"), float(np.mean(res[k][1])), res[k][2]) for k in order]


def _cif_tokens(line):
    """Split one mmCIF data line into tokens (single/double quotes respected)."""
    out, i, n = [], 0, len(line)
    while i < n:
        c = line[i]
        if c in " \t":
            i += 1; continue
        if c in "'\"":
            j = i + 1
            while j < n and not (line[j] == c and (j + 1 == n or line[j + 1] in " \t")):
                j += 1
            out.append(line[i + 1:j]); i = j + 1
        else:
            j = i
            while j < n and line[j] not in " \t":
                j += 1
            out.append(line[i:j]); i = j
    return out


def is_mmcif(text):
    head = text[:200000]
    return "_atom_site." in head and "loop_" in head


def cif_to_pdb(text, chain):
    """Minimal, dependency-free mmCIF -> PDB-format converter for protein atoms (first model, first alt-loc).
    Uses author chain ids and author residue numbers (what users see in the file). Only the requested chain is
    written, relabelled 'A'. Returns (pdb_text, 'A'). Raises EmbedError on anything unusual."""
    lines = text.splitlines()
    cols, rows, i = [], [], 0
    while i < len(lines):
        if lines[i].strip() == "loop_":
            j = i + 1; cur = []
            while j < len(lines) and lines[j].startswith("_atom_site."):
                cur.append(lines[j].strip()[len("_atom_site."):]); j += 1
            if cur:
                cols = cur; i = j; break
        i += 1
    if not cols:
        raise EmbedError(400, "mmCIF file has no _atom_site table")
    ix = {c: k for k, c in enumerate(cols)}
    need = ["group_PDB", "label_atom_id", "label_comp_id", "Cartn_x", "Cartn_y", "Cartn_z"]
    if any(c not in ix for c in need):
        raise EmbedError(400, "mmCIF _atom_site table lacks required columns (atom, residue, x/y/z)")
    chcol = "auth_asym_id" if "auth_asym_id" in ix else "label_asym_id"
    rncol = "auth_seq_id" if "auth_seq_id" in ix else "label_seq_id"
    bcol = "B_iso_or_equiv" if "B_iso_or_equiv" in ix else None
    atoms, chains, buf = [], [], ""
    for ln in lines[i:]:
        if ln.startswith(("loop_", "#", "_")) or ln.startswith("data_"):
            break
        buf = buf + " " + ln.strip() if buf else ln.strip()
        t = _cif_tokens(buf)
        if len(t) < len(cols):
            continue            # record continues on next line
        t, buf = t[:len(cols)], ""
        if t[ix["group_PDB"]] not in ("ATOM", "HETATM"):
            continue
        if "pdbx_PDB_model_num" in ix and t[ix["pdbx_PDB_model_num"]] not in ("1", "."):
            continue
        al = t[ix["label_alt_id"]] if "label_alt_id" in ix else "."
        if al not in (".", "?", "A"):
            continue
        atoms.append(t)
        if t[ix[chcol]] not in chains:
            chains.append(t[ix[chcol]])
        if len(atoms) > 400000:
            raise EmbedError(400, "mmCIF file too large")
    if not atoms:
        raise EmbedError(422, "no atoms found in the mmCIF file")
    want = chain if chain in chains else (chain.upper() if chain.upper() in chains else None)
    if want is None:
        if len(chains) == 1:
            want = chains[0]
        else:
            raise EmbedError(422, f"chain {chain} not found in the structure (chains present: {', '.join(chains[:20])})")
    out = []
    for n, t in enumerate(atoms, 1):
        if t[ix[chcol]] != want:
            continue
        hetatm = t[ix["group_PDB"]]
        resn = t[ix["label_comp_id"]][:3].rjust(3)
        if hetatm == "HETATM" and t[ix["label_comp_id"]] not in THREE:
            continue
        rn = t[ix[rncol]]
        if not re.fullmatch(r"-?[0-9]{1,4}", rn):
            raise EmbedError(422, f"residue number {rn} cannot be represented; please convert the file to PDB format")
        ic = t[ix["pdbx_PDB_ins_code"]] if "pdbx_PDB_ins_code" in ix else "?"
        ic = " " if ic in (".", "?") else ic[:1]
        try:
            x, y, z = (float(t[ix[k]]) for k in ("Cartn_x", "Cartn_y", "Cartn_z"))
            b = float(t[ix[bcol]]) if bcol else 0.0
        except ValueError:
            raise EmbedError(422, "mmCIF coordinates could not be read")
        an = t[ix["label_atom_id"]].strip('"')
        an = (" " + an).ljust(4) if len(an) < 4 else an[:4]
        el = (t[ix["type_symbol"]] if "type_symbol" in ix else an.strip()[:1]).rjust(2)
        out.append(f"{hetatm:<6}{n % 100000:5d} {an} {resn} A{int(rn):4d}{ic}   {x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{b:6.2f}          {el}")
    if not out:
        raise EmbedError(422, f"chain {want} has no protein atoms")
    return "\n".join(out) + "\nEND\n", "A"


def find_foldseek(path=None):
    """Explicit path > KINCROSS_FOLDSEEK > `foldseek` on PATH. Returns an executable path or None."""
    for c in (path, os.environ.get("KINCROSS_FOLDSEEK")):
        if c:
            return c if os.path.isfile(c) and os.access(c, os.X_OK) else None
    return shutil.which("foldseek")


def parse_pdb_plddt(pdb_text):
    return np.array([r[2] for r in parse_chain(pdb_text, "A")])


def pdb_to_3di(pdb_text, acc="query", chain="A", mask=True, foldseek=None):
    """Returns (aa_seq, masked_3di, combined, plddt_array, resnums). With mask=True and chain A this is exactly
    foldseek_util.get_struc_seq(plddt_mask=True). Residue numbers are those written in the file."""
    foldseek = find_foldseek(foldseek)
    if foldseek is None:
        raise EmbedError(500, "Foldseek binary not found. Install Foldseek (https://github.com/steineggerlab/foldseek; e.g. `conda install -c conda-forge -c bioconda foldseek`) and pass --foldseek /path/to/foldseek or set KINCROSS_FOLDSEEK", "MISSING_DEPENDENCY")
    d = tempfile.mkdtemp(prefix="kcfs_")
    try:
        p = os.path.join(d, f"{re.sub(r'[^A-Za-z0-9]', '_', acc)}.pdb"); out = os.path.join(d, "o.tsv")
        open(p, "w").write(pdb_text)
        try:
            subprocess.run([foldseek, "structureto3didescriptor", "-v", "0", "--threads", "1", "--chain-name-mode", "1", p, out],
                           check=True, timeout=120, cwd=d, capture_output=True)
        except subprocess.TimeoutExpired:
            raise EmbedError(504, "Foldseek timed out")
        except subprocess.CalledProcessError:
            raise EmbedError(422, "Foldseek could not read the structure file")
        lines = [l for l in open(out).read().splitlines() if l.strip()]
    finally:
        shutil.rmtree(d, ignore_errors=True)
    if not lines:
        raise EmbedError(422, "Foldseek found no protein chain in the file")
    chains = {l.split("\t")[0].split(" ")[0].rsplit("_", 1)[-1]: l for l in lines}
    if chain not in chains:
        if len(chains) == 1:
            chain = next(iter(chains))      # single-chain file: use the chain that is there
        else:
            raise EmbedError(422, f"chain {chain} not found in the structure (chains present: {', '.join(chains)})")
    desc, seq, struc = chains[chain].split("\t")[:3]
    rows = [r for r in parse_chain(pdb_text, chain) if r[3]]
    if len(rows) != len(struc):
        raise EmbedError(422, f"structure/residue length mismatch ({len(rows)} vs {len(struc)}); the file may contain unusual residues")
    if any(r[1] != "X" and c != "X" and r[1] != c for r, c in zip(rows, seq)):
        raise EmbedError(422, "residue names in the file do not agree with Foldseek's reading of it")
    pl = np.array([r[2] for r in rows]); resnums = [r[0] for r in rows]
    if mask:
        s = np.array(list(struc)); s[pl < PLDDT_CUT] = "#"; struc = "".join(s)
    return seq, struc, "".join(a + b.lower() for a, b in zip(seq, struc)), pl, resnums


def clean_sequence(raw):
    """Accepts plain or FASTA text. Returns an upper-case 20-letter sequence or raises EmbedError(400)."""
    lines = [l.strip() for l in raw.strip().splitlines() if l.strip() and not l.startswith(">")]
    seq = re.sub(r"\s+", "", "".join(lines)).upper()
    if not seq:
        raise EmbedError(400, "empty sequence", "INVALID_SEQUENCE")
    bad = sorted(set(seq) - AA20)
    if bad:
        raise EmbedError(400, f"sequence contains characters that are not one of the 20 standard amino acids: {''.join(bad)}", "INVALID_SEQUENCE")
    if len(seq) < MIN_LEN:
        raise EmbedError(400, f"sequence is too short (minimum {MIN_LEN} residues)", "UNSUPPORTED_LENGTH")
    if len(seq) > MAX_LEN:
        raise EmbedError(400, f"sequence is too long ({len(seq)} aa; maximum {MAX_LEN})", "UNSUPPORTED_LENGTH")
    return seq


def find_saprot_weights(path=None):
    """Explicit path > KINCROSS_SAPROT_WEIGHTS. Must be a local folder holding the westlake-repl/SaProt_650M_AF2 snapshot."""
    p = path or os.environ.get("KINCROSS_SAPROT_WEIGHTS")
    if not p or not os.path.isfile(os.path.join(p, "config.json")):
        raise EmbedError(500, "SaProt-650M (AF2) weights not found. Download them once with "
                              "`huggingface-cli download westlake-repl/SaProt_650M_AF2 --local-dir <folder>` (about 2.6 GB), then pass "
                              "--saprot <folder> or set KINCROSS_SAPROT_WEIGHTS" + (f" (looked in: {p})" if p else ""), "MISSING_DEPENDENCY")
    return p


class Embedder:
    """SaProt-650M (AF2), last hidden layer, <cls>/<eos> removed -> (L, 1280) float32. One protein per forward pass
    (no padding), exactly as the released pipeline."""
    def __init__(self, device, weights=None):
        import torch
        from transformers import EsmTokenizer, EsmForMaskedLM
        w = find_saprot_weights(weights)
        self.torch, self.dev = torch, device
        self.tok = EsmTokenizer.from_pretrained(w)
        self.model = EsmForMaskedLM.from_pretrained(w).to(device).eval()

    def embed_combined(self, combined):
        torch = self.torch
        with torch.no_grad():
            inp = self.tok(combined, return_tensors="pt")
            inp = {k: v.to(self.dev) for k, v in inp.items()}
            inp["output_hidden_states"] = True
            try:
                out = self.model.esm(**inp)
            except torch.cuda.OutOfMemoryError:
                torch.cuda.empty_cache()
                raise EmbedError(503, f"GPU ran out of memory embedding a protein of {len(combined)//2} residues; use a GPU with more memory or --device cpu", "GPU_MEMORY")
            idx = int((inp["input_ids"] == self.tok.eos_token_id).int().argmax(-1)[0])
            e = out["hidden_states"][-1][0][1:idx].float().cpu().numpy()
            if self.dev.type == "cuda":
                torch.cuda.empty_cache()
        return e

    def embed_sequence_only(self, seq):
        return self.embed_combined("".join(a + "#" for a in seq))
