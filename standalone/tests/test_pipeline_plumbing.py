"""Everything that can be tested without SaProt weights, Foldseek or network. Embeddings here are RANDOM numbers injected into the cache:
these tests check bookkeeping (windows, numbering, validation, batching, caching, errors), not biology."""
import csv, hashlib, json
from pathlib import Path
import numpy as np, pytest
from conftest import SEQ, make_pdb, needs_ck, CK
from kincross import embed as E
from kincross.errors import KinCROSSError


def test_masking_rule_below_70(fake_foldseek):
    seq = "ACDEFGHIKLMNPQRSTVWY"
    pl = [95, 70.0, 69.99, 50, 90, 70.01, 10, 100, 70, 69, 80, 80, 80, 80, 80, 80, 80, 80, 80, 80]
    s, struc, comb, p, resnums = E.pdb_to_3di(make_pdb(seq, pl), "x", "A", mask=True, foldseek=fake_foldseek)
    assert s == seq
    masked = [i for i, c in enumerate(struc) if c == "#"]
    assert masked == [i for i, b in enumerate(pl) if b < 70.0]      # strictly below 70; exactly 70.0 is kept
    assert comb == "".join(a + b.lower() for a, b in zip(seq, struc))   # amino acid upper case, 3Di lower case, '#' stays '#'
    _, struc2, _, _, _ = E.pdb_to_3di(make_pdb(seq, pl), "x", "A", mask=False, foldseek=fake_foldseek)
    assert "#" not in struc2                                            # experimental structures: no masking


def test_cif_to_pdb_roundtrip(fake_foldseek):
    cif = """data_x
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA SER A B 10 0.0 0.0 0.0 91.0 1
ATOM 2 C CA THR A B 11 3.8 0.0 0.0 40.0 1
ATOM 3 C CA TYR A B 12 7.6 0.0 0.0 80.0 1
ATOM 4 C CA TYR B C 5 7.6 0.0 0.0 80.0 1
#
"""
    assert E.is_mmcif(cif)
    pdb, ch = E.cif_to_pdb(cif, "B")
    assert ch == "A"
    seq, struc, _, pl, resnums = E.pdb_to_3di(pdb, "c", "A", True, foldseek=fake_foldseek)
    assert seq == "STY" and resnums == ["10", "11", "12"] and struc[1] == "#" and struc[0] != "#"
    with pytest.raises(KinCROSSError) as e:
        E.cif_to_pdb(cif, "Z")
    assert e.value.code == "STRUCTURE_UNREADABLE"


def test_clean_sequence_errors():
    assert E.clean_sequence(">p\nMKT\nAYIAKQRQISFVK") == "MKTAYIAKQRQISFVK"
    for bad, code in (("MKTAYIAKQRQISFVKX", "INVALID_SEQUENCE"), ("MKT", "UNSUPPORTED_LENGTH"), ("", "INVALID_SEQUENCE"), ("M" * 5701, "UNSUPPORTED_LENGTH")):
        with pytest.raises(KinCROSSError) as e:
            E.clean_sequence(bad)
        assert e.value.code == code


def test_missing_foldseek_and_saprot(tmp_path, monkeypatch):
    monkeypatch.delenv("KINCROSS_FOLDSEEK", raising=False); monkeypatch.delenv("KINCROSS_SAPROT_WEIGHTS", raising=False)
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(KinCROSSError) as e:
        E.pdb_to_3di(make_pdb("ACDEFGHIKLMNPQRSTVWY", [90] * 20), foldseek=None)
    assert e.value.code == "MISSING_DEPENDENCY" and "foldseek" in e.value.msg.lower()
    with pytest.raises(KinCROSSError) as e:
        E.find_saprot_weights(str(tmp_path / "nope"))
    assert e.value.code == "MISSING_DEPENDENCY" and "huggingface-cli" in e.value.msg


def test_checkpoint_errors(tmp_path, monkeypatch):
    from kincross import checkpoints as ck
    monkeypatch.delenv("KINCROSS_CHECKPOINTS", raising=False)
    with pytest.raises(KinCROSSError) as e:
        ck.locate(None)
    assert e.value.code == "CHECKPOINT_UNAVAILABLE"
    with pytest.raises(KinCROSSError) as e:
        ck.locate(tmp_path)
    assert e.value.code == "CHECKPOINT_UNAVAILABLE"
    for s in ck.SEEDS:
        (tmp_path / f"seed{s}").mkdir(); (tmp_path / f"seed{s}" / "best_model.pt").write_bytes(b"not a checkpoint")
    with pytest.raises(KinCROSSError) as e:
        ck.verify(ck.locate(tmp_path))
    assert e.value.code == "CHECKPOINT_HASH_MISMATCH"


def test_catalog():
    from kincross.catalog import Catalog
    c = Catalog()
    assert len(c.by_acc) == 397 and len(c.accessions()) == 383 and len(c.accessions(True)) == 397
    assert c.resolve("cdk2")["accession"] == "P24941" and c.resolve("P24941")["gene"] == "CDK2"
    assert c.resolve("ATR")["input"] == "first256_fallback"
    with pytest.raises(KinCROSSError) as e:
        c.resolve("CDK22X")
    assert e.value.code == "UNKNOWN_KINASE"
    assert len(c.atlas_mean) == 383


# ------------------------------------------------------------------ model-level tests with injected random embeddings
@pytest.fixture()
def kc(tmp_path, fake_foldseek):
    if not CK:
        pytest.skip("set KINCROSS_CHECKPOINTS")
    from kincross.predictor import KinCROSS
    k = KinCROSS(checkpoints=CK, device="cpu", cache_dir=tmp_path / "cache", foldseek=fake_foldseek, offline=True, batch_size=4)
    rng = np.random.default_rng(1)
    for acc in ("P24941", "P49841", "P31749"):                          # CDK2, GSK3B, AKT1
        k.cache.put("kin_" + acc, rng.normal(size=(400, 1280)).astype("float32"), {"mode": "test"}, "A" * 400)
    for acc in ("P04637",):
        k.cache.put("af_" + acc, rng.normal(size=(len(SEQ), 1280)).astype("float32"), {"mode": "test", "plddt": [90.0] * len(SEQ)}, SEQ)
    return k


@needs_ck
def test_single_equals_batch_and_cache(kc):
    from kincross.predictor import Request
    reqs = [Request(kinase=k, substrate="P04637", position=p) for k in ("CDK2", "GSK3B", "AKT1") for p in (15, 20, 33, 46, 315 - 200)]
    reqs = [r for r in reqs]                       # all S/T/Y?
    ok_pos = [i + 1 for i, c in enumerate(SEQ) if c in "STY"][:5]
    reqs = [Request(kinase=k, substrate="P04637", position=p) for k in ("CDK2", "GSK3B", "AKT1") for p in ok_pos]
    batch = kc.score_many(reqs)
    for r, b in zip(reqs, batch):
        s = kc.score_many([r])[0]
        assert abs(s["logit"] - b["logit"]) < 1e-4           # batching does not change results beyond float noise
        assert s["motif"].count("[") == 1 and s["status"] == "ok"
    assert kc.stats["emb_mem_hit"] + kc.stats["emb_disk_hit"] > 0   # embeddings reused, nothing recomputed (offline would have failed)
    b0 = batch[0]
    p = (1 / (1 + np.exp(-np.array([b0["seed_logit_42"], b0["seed_logit_43"], b0["seed_logit_44"]])))).mean()
    assert abs(np.log(p / (1 - p)) - b0["logit"]) < 1e-5   # released aggregation: logit of mean sigmoid


@needs_ck
def test_error_reporting(kc):
    from kincross.predictor import Request
    ok = [i + 1 for i, c in enumerate(SEQ) if c == "S"][0]
    nonsty = next(i + 1 for i, c in enumerate(SEQ) if c not in "STY")
    cases = [
        (Request("NOTAKINASE", ok, "P04637"), "UNKNOWN_KINASE"),
        (Request("CDK2", ok, "P04637", residue="Y"), "RESIDUE_MISMATCH"),
        (Request("CDK2", 0, "P04637"), "INVALID_POSITION"),
        (Request("CDK2", 10 ** 5, "P04637"), "INVALID_POSITION"),
        (Request("CDK2", "abc", "P04637"), "INVALID_POSITION"),
        (Request("CDK2", nonsty, "P04637"), "NOT_STY"),
        (Request("CDK2", ok, "P99999"), "NETWORK_ERROR"),                       # not cached + offline
        (Request("CDK2", ok, "", sequence="MKTAYIAKQRQISFVKX"), "INVALID_SEQUENCE"),
        (Request("CDK2", ok, "", sequence="MKTAYIAK"), "UNSUPPORTED_LENGTH"),
        (Request("CDK2", ok, "", sequence="MKTAYIAKQRQISFVKSHFSRQ", ), "MISSING_DEPENDENCY"),   # no SaProt weights here
        (Request("CDK2", ok, ""), "INVALID_INPUT"),
        (Request("CDK2", ok, "P04637", sequence=SEQ), "INVALID_INPUT"),
        (Request("CDK2", ok, "", structure="/nonexistent.pdb"), "STRUCTURE_UNREADABLE"),
    ]
    out = kc.score_many([c[0] for c in cases])
    for (r, code), o in zip(cases, out):
        assert o["status"] == "error" and o["error_code"] == code, (code, o)
        assert o["error"]
    with pytest.raises(KinCROSSError):
        kc.score("NOTAKINASE", "P04637", ok)


@needs_ck
def test_first256_kinase_flagged_and_standardise(kc):
    from kincross.predictor import Request
    rng = np.random.default_rng(2)
    kc.cache.put("kin_Q13535", rng.normal(size=(300, 1280)).astype("float32"), {"mode": "test"}, "A" * 300)
    ok = [i + 1 for i, c in enumerate(SEQ) if c == "S"][0]
    rows = kc.score_many([Request(k, ok, "P04637") for k in ("CDK2", "GSK3B", "AKT1", "ATR")])
    assert rows[3]["kinase_input"] == "first256_fallback" and "first 256" in rows[3]["notes"]
    kc.standardise(rows)
    z = [r["z_standardised"] for r in rows]
    assert z[3] is None                                          # ATR has no atlas mean -> no z
    assert all(v is not None for v in z[:3]) and abs(sum(z[:3])) < 1e-9   # 3 kinases with atlas means -> centred z


@needs_ck
def test_structure_input_numbering(kc, tmp_path, fake_foldseek):
    from kincross.predictor import Request
    seq = SEQ[:60]
    pdb = tmp_path / "s.pdb"; pdb.write_text(make_pdb(seq, [90] * 30 + [40] * 30, start=101))
    # E.embedder is unavailable (no SaProt weights) -> inject through the cache by computing the key like the predictor
    text, chain, _ = kc._read_structure(str(pdb), "A", "predicted")
    key = "struct_" + hashlib.sha256((text + "|" + chain + "|predicted").encode()).hexdigest()[:32]
    s, struc, comb, pl, resnums = E.pdb_to_3di(text, "upload", "A", True, foldseek=fake_foldseek)
    kc.cache.put(key, np.random.default_rng(3).normal(size=(60, 1280)).astype("float32"),
                 {"mode": "uploaded_structure", "kind": "predicted", "chain": "A", "resnums": resnums, "plddt": [float(x) for x in pl], "masked_fraction": 0.5, "seconds": 0}, s)
    first_s = next(i for i, c in enumerate(seq) if c in "STY")
    r = kc.score("CDK2", "", 101 + first_s, structure=str(pdb), residue=seq[first_s])         # file numbering
    assert r["residue"] == seq[first_s]
    r2 = kc.score("CDK2", "", first_s + 1, structure=str(pdb), sequence=seq)                  # sequence numbering
    assert abs(r["logit"] - r2["logit"]) < 1e-6
    with pytest.raises(KinCROSSError) as e:
        kc.score("CDK2", "", first_s + 1, structure=str(pdb), sequence=seq[:-1] + ("A" if seq[-1] != "A" else "G"))
    assert e.value.code == "STRUCTURE_UNREADABLE"


@needs_ck
def test_cli_batch_csv(kc, tmp_path):
    from kincross import cli
    inp = tmp_path / "in.csv"; ok = [i + 1 for i, c in enumerate(SEQ) if c in "STY"][:3]
    inp.write_text("substrate,position,residue,tag\n" + "\n".join(f"P04637,{p},{SEQ[p - 1]},r{p}" for p in ok) + "\nP04637,999999,S,badrow\n")
    out = tmp_path / "out.csv"
    rc = cli.main(["batch", str(inp), str(out), "--kinases", "CDK2,GSK3B", "--checkpoints", CK, "--device", "cpu", "--cache", str(kc.cache.root), "--offline"])
    rows = list(csv.DictReader(open(out)))
    assert len(rows) == 8 and sum(r["status"] == "ok" for r in rows) == 6 and sum(r["error_code"] == "INVALID_POSITION" for r in rows) == 2 and rc == 0


@needs_ck
def test_zero_based_flag(kc):
    ok = [i + 1 for i, c in enumerate(SEQ) if c == "S"][0]
    a = kc.score("CDK2", "P04637", ok)
    from kincross import cli
    import io, contextlib
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        cli.main(["score", "--kinase", "CDK2", "--substrate", "P04637", "--position", str(ok - 1), "--zero-based", "--checkpoints", CK, "--device", "cpu", "--cache", str(kc.cache.root), "--offline"])
    assert f"{a['logit']:.5f}" in buf.getvalue()
