"""Hash locks. A locked file is never changed: make a new lock version and log why. UNTESTED."""
import hashlib, json
from pathlib import Path
from .config import science_hash
from .errors import LockError
from .state import sha256_file, atomic_write_text

DOCS = ["RULES.md", "TEST_PLAN.md", "PIPELINE.md", "requirements.lock", "data_manifest.yaml"]

def repo_files(root):
    root = Path(root)
    files = [p for pat in ("ufd/**/*.py", "tests/*.py", "data/*.csv") for p in root.glob(pat)]
    files += [root / d for d in DOCS]
    return sorted(files)

def external_files(cfg):
    p = cfg["paths"]; out = {}
    census = Path(p["census_data"]) if p.get("census_data") else None
    for key in ("simple_utils", "known_objects", "footprint_map", "extra_dev_positions"):
        if p.get(key):
            out[key] = Path(p[key])
    if census:
        out["official_mask"] = census / p["official_mask"]
        for f in census.glob("DELVE_Census_sims_*.fits"):
            out[f.name] = f
    return out

def code_hash(root, cfg):
    h = hashlib.sha256(science_hash(cfg).encode())
    for f in repo_files(root):
        h.update(str(f.relative_to(root)).encode()); h.update(sha256_file(f).encode())
    for name, f in sorted(external_files(cfg).items()):
        h.update(name.encode()); h.update(sha256_file(f).encode())
    return h.hexdigest()

def create(root, cfg, version, reason):
    path = Path(root) / "locks" / f"LOCK-{version}.json"
    if path.exists():
        raise LockError("that lock version exists; locked files are never overwritten")
    rec = dict(version=version, reason=reason, run_hash=code_hash(root, cfg),
               note="a lock records contents; it does not mean they were validated",
               files={str(f.relative_to(root)): sha256_file(f) for f in repo_files(root)},
               external={k: sha256_file(f) for k, f in external_files(cfg).items()})
    atomic_write_text(path, json.dumps(rec, indent=1))
    return rec

def verify(root, cfg, version):
    rec = json.loads((Path(root) / "locks" / f"LOCK-{version}.json").read_text())
    if rec["run_hash"] != code_hash(root, cfg):
        raise LockError("code, config, rules or external inputs differ from the lock")
    return rec
