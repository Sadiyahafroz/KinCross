"""Per-protein embedding cache on disk: one .npy (L x 1280, float32) + one .json (sequence, metadata) per protein.
Written atomically; safe to delete at any time."""
import json, os, tempfile
from pathlib import Path
import numpy as np


class DiskCache:
    def __init__(self, root):
        self.root = Path(root).expanduser()
        (self.root / "embeddings").mkdir(parents=True, exist_ok=True)

    def _p(self, key, ext):
        return self.root / "embeddings" / f"{key}.{ext}"

    def get(self, key):
        a, m = self._p(key, "npy"), self._p(key, "json")
        if a.exists() and m.exists():
            try:
                meta = json.loads(m.read_text())
                return np.load(a), meta, meta["sequence"]
            except Exception:
                return None      # corrupt/partial entry: recompute
        return None

    def put(self, key, per_residue, meta, seq):
        for ext, writer in (("npy", lambda f: np.save(f, per_residue.astype(np.float32))),
                            ("json", lambda f: f.write(json.dumps({**meta, "sequence": seq}).encode()))):
            fd, tmp = tempfile.mkstemp(dir=self.root / "embeddings", suffix=".tmp")
            with os.fdopen(fd, "wb") as f:
                writer(f)
            os.replace(tmp, self._p(key, ext))

    def read_json(self, name, default):
        p = self.root / name
        return json.loads(p.read_text()) if p.exists() else default

    def write_json(self, name, obj):
        (self.root / name).write_text(json.dumps(obj))
