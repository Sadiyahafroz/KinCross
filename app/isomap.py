"""Full-length isoform -> canonical residue mapping (added 2026-12-14). Pure functions; no scores, no model.

A residue of an isoform is mapped to the canonical protein only if it lies inside an EXACT-identity block of the
full-length alignment that is at least MIN_BLOCK long, with at least FLANK identical residues on each side (a side
that is a true shared protein end, i.e. both sequences start/end there together, needs none).
Everything else (inserted or replaced regions, residues next to a splice junction, short blocks) stays unmapped.
Identity blocks come from difflib.SequenceMatcher(autojunk=False): an ordered chain of longest exact matches, so a repeat
copy cannot be matched out of order. This is the same kind of 'only exact evidence' rule as the 15-residue window rule it
supplements; the two are cross-checked in the validation scripts."""
import difflib, json, re, threading, urllib.request
from pathlib import Path

FLANK = 7
MIN_BLOCK = 15
MAX_LEN = 6000          # longer proteins are not aligned (stay unmapped)
_LOCK = threading.Lock()
_MEM = {}

def identity_blocks(canon, iso):
    sm = difflib.SequenceMatcher(None, canon, iso, autojunk=False)
    return [(a, b, n) for a, b, n in sm.get_matching_blocks() if n > 0]

def map_positions(canon, iso, blocks=None):
    """list m, len(iso)+1; m[p] = canonical 1-based position for isoform 1-based position p, or 0 if not reliably mapped."""
    if len(canon) > MAX_LEN or len(iso) > MAX_LEN:
        return [0] * (len(iso) + 1)
    blocks = blocks if blocks is not None else identity_blocks(canon, iso)
    m = [0] * (len(iso) + 1)
    for ci, ii, n in blocks:
        if n < MIN_BLOCK:
            continue
        left_term = (ci == 0 and ii == 0)
        right_term = (ci + n == len(canon) and ii + n == len(iso))
        for k in range(n):
            if (k >= FLANK or left_term) and (n - 1 - k >= FLANK or right_term):
                m[ii + k + 1] = ci + k + 1
    return m

def fetch_isoform_fasta(acc, cache_dir, timeout=25):
    """Isoform sequence from UniProt (public accession only is sent). Cached on disk. Returns sequence or None."""
    if not re.fullmatch(r"[A-Z][A-Z0-9]{5,9}-\d{1,3}", acc or ""):
        return None
    cd = Path(cache_dir); f = cd / f"{acc}.fasta"
    with _LOCK:
        if acc in _MEM:
            return _MEM[acc]
        txt = None
        if f.exists():
            txt = f.read_text()
        else:
            try:
                req = urllib.request.Request(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", headers={"User-Agent": "kincross-lab-server"})
                txt = urllib.request.urlopen(req, timeout=timeout).read().decode()
                cd.mkdir(parents=True, exist_ok=True); f.write_text(txt)
            except Exception:
                return None
        lines = txt.strip().splitlines()
        if not lines or not lines[0].startswith(">") or f"|{acc}|" not in lines[0]:
            return None
        seq = "".join(lines[1:]).strip()
        if not re.fullmatch(r"[A-Z]+", seq):
            return None
        _MEM[acc] = seq
        return seq

def matches_scorer(seq, length, sites):
    """The fetched isoform sequence must be the one the model scored: same length, and every returned site (position,
    residue, motif) must be reproduced exactly (motifs are 7+site+7, truncated, not padded, at protein ends)."""
    if length is not None and len(seq) != int(length):
        return False
    for s in sites:
        p = int(s["position"])
        if p < 1 or p > len(seq) or seq[p - 1] != s["residue"]:
            return False
        mo = s.get("motif")
        if mo is not None and mo != seq[max(0, p - 8):p - 1] + "[" + seq[p - 1] + "]" + seq[p:p + 7]:
            return False
    return True
