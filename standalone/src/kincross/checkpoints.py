"""Locate, verify (sha256) and fetch the released checkpoints (release catalytic-domain-m12-v2-20261111-rc2)."""
import hashlib, os, tarfile, tempfile, urllib.request
from pathlib import Path
from .errors import KinCROSSError

RELEASE = "catalytic-domain-m12-v2-20261111-rc2"
SEEDS = (42, 43, 44)
CHECKPOINT_SHA256 = {
    42: "5f773073041a581d47f76f9d94b4e775fbb5c1090ef2313af39435e36e1709da",
    43: "b8ca63046a04643037ab0ffb8fb3b869fbe74f9e596334accb7a56fb2a006e2a",
    44: "b3f3936af7619c5972f986256c0c0c223e55fd3dc41d2aa1feeded7d86a0c78c",
}
# Files of the dataset record "KinCROSS prediction atlas and model checkpoints" (sha256 of each file as deposited).
# `kincross fetch` needs the direct download link of the file, which is shown on the record page (--url).
DATA_FILES = {
    "checkpoints": ("KinCROSS_RC2_checkpoints_DRAFT.tar.gz", "506c0292ad3e31609f6056b8202754f9197c6376c492a5321b2362f2839c8e1e"),
    "atlas": ("KinCROSS_RC2_atlas_DRAFT.tar.gz", "ccc841cf90fe09f7e693353f8c7d0314b86297118e592a80897494394426625f"),
    # companion file (1.6 GB, not an archive)
    "kinase-embeddings": ("KinCROSS_kinase_embeddings.h5", "1c3789f0f957c6bf3bd1ea8eaade98c96b497667ba4a21935fe0bc8903591293"),
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def locate(root=None):
    """Return {seed: Path}. `root` may be the folder holding seed42/43/44 or its parent that holds `checkpoints/`."""
    root = root or os.environ.get("KINCROSS_CHECKPOINTS")
    if not root:
        raise KinCROSSError("CHECKPOINT_UNAVAILABLE", "no checkpoint folder given. Pass --checkpoints <folder> (containing seed42/best_model.pt, "
                            "seed43/..., seed44/...), set KINCROSS_CHECKPOINTS, or download the checkpoints from the dataset record and run "
                            "`kincross fetch checkpoints --dest <folder> --url <direct download link>`")
    root = Path(root).expanduser()
    for base in (root, root / "checkpoints"):
        paths = {s: base / f"seed{s}" / "best_model.pt" for s in SEEDS}
        if all(p.is_file() for p in paths.values()):
            return paths
    missing = [f"seed{s}/best_model.pt" for s in SEEDS if not (root / f"seed{s}" / "best_model.pt").is_file()
               and not (root / "checkpoints" / f"seed{s}" / "best_model.pt").is_file()]
    raise KinCROSSError("CHECKPOINT_UNAVAILABLE", f"checkpoint file(s) not found under {root}: {', '.join(missing)}")


def verify(paths, quiet=True):
    for s, p in paths.items():
        got = sha256(p)
        if got != CHECKPOINT_SHA256[s]:
            raise KinCROSSError("CHECKPOINT_HASH_MISMATCH", f"{p} has sha256 {got[:12]}..., expected {CHECKPOINT_SHA256[s][:12]}... "
                                "(wrong or damaged file; re-download from the dataset record)")
    return True


def load_models(root=None, device="cpu"):
    """Verify hashes, then load the three seed models (eval mode)."""
    import torch
    from .model import M12Model
    paths = locate(root)
    verify(paths)
    models = []
    for s in SEEDS:
        # The files are PyTorch pickles; they are unpickled only after the sha256 above matched the released file.
        ck = torch.load(paths[s], map_location=device, weights_only=False)
        m = M12Model().to(device).eval()
        m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["state_dict"].items()}, strict=True)
        models.append(m)
    return models


def fetch(what, dest, url=None):
    """Download a file of the dataset record from its direct download link `url`, check its sha256, unpack it into `dest`."""
    name, want = DATA_FILES[what]
    if not url:
        raise KinCROSSError("INVALID_INPUT", f"give the direct download link of {name} with --url (copy it from the dataset record page)")
    dest = Path(dest).expanduser(); dest.mkdir(parents=True, exist_ok=True)
    if not name.endswith(".tar.gz"):          # plain file: download, verify, move into place
        tmp = dest / (name + ".part")
        try:
            urllib.request.urlretrieve(url, tmp)
        except Exception as e:
            raise KinCROSSError("NETWORK_ERROR", f"could not download {name} from {url} ({type(e).__name__}: {e})")
        if sha256(tmp) != want:
            tmp.unlink(); raise KinCROSSError("CHECKPOINT_HASH_MISMATCH", f"{name}: sha256 does not match the expected {want[:12]}...; file removed")
        os.replace(tmp, dest / name); return dest
    fd, tmp = tempfile.mkstemp(suffix=".tar.gz", dir=dest); os.close(fd)
    try:
        try:
            urllib.request.urlretrieve(url, tmp)
        except Exception as e:
            raise KinCROSSError("NETWORK_ERROR", f"could not download {name} from {url} ({type(e).__name__}: {e}). "
                                "If the link needs a login or an access key, download the file by hand and use --checkpoints / --atlas on the unpacked folder")
        got = sha256(tmp)
        if got != want:
            raise KinCROSSError("CHECKPOINT_HASH_MISMATCH", f"{name}: sha256 {got[:12]}... does not match the expected {want[:12]}...; not unpacked")
        with tarfile.open(tmp) as t:
            for m in t.getmembers():       # refuse path tricks
                if m.name.startswith("/") or ".." in Path(m.name).parts or not (m.isfile() or m.isdir()):
                    raise KinCROSSError("INVALID_INPUT", f"unsafe member in archive: {m.name}")
            t.extractall(dest)
    finally:
        os.path.exists(tmp) and os.remove(tmp)
    return dest
