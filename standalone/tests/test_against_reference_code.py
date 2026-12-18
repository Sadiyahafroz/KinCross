"""The standalone predictor must give the same numbers as the frozen reference implementation (kincross/infer_embeddings.py of the
released code package) for identical embeddings."""
import sys, tempfile
from pathlib import Path
import numpy as np
from conftest import needs_ref, CK, REF


@needs_ref
def test_same_as_reference_infer(tmp_path):
    sys.path.insert(0, REF)
    import infer_embeddings                                   # reference
    from kincross import checkpoints as ck
    rng = np.random.default_rng(0)
    k = rng.normal(size=(6, 604, 1280)).astype("float32"); mask = np.zeros((6, 604), dtype="float32")
    for i, L in enumerate((100, 250, 300, 350, 604, 258)):
        mask[i, :L] = 1; k[i, L:] = 0
    s = rng.normal(size=(6, 101, 1280)).astype("float32")
    np.savez(tmp_path / "in.npz", kinase_embeddings=k, kinase_mask=mask, substrate_embeddings=s)
    ref = infer_embeddings.infer(CK, tmp_path / "in.npz")
    import torch
    models = ck.load_models(CK, "cpu")
    with torch.no_grad():
        per = np.stack([m(torch.from_numpy(k), torch.from_numpy(mask), torch.from_numpy(s))[0].numpy() for m in models])
    from kincross.predictor import KinCROSS
    _, logit = KinCROSS.aggregate(per)
    assert np.abs(per - ref["seed_logits"]).max() < 1e-4
    assert np.abs(logit - ref["ensemble_logit"]).max() < 1e-4
    print("max |diff| per-seed", np.abs(per - ref["seed_logits"]).max(), "ensemble", np.abs(logit - ref["ensemble_logit"]).max())
