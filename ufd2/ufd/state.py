"""Atomic unit results + resume ledger. UNTESTED."""
import json, os, tempfile, hashlib, time
from pathlib import Path
from .errors import (Status, UfdError, LockError, BudgetStop, AccessRefused, ConfigError, GateError,
                     MemoryGuard)

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

def atomic_write_text(path, text):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=path.parent, prefix=".tmp-")
    with os.fdopen(fd, "w") as f:
        f.write(text); f.flush(); os.fsync(f.fileno())
    os.replace(tmp, path)

class Ledger:
    """one JSON file per unit. A unit result belongs to exactly one run_hash (config + code)."""
    def __init__(self, root, run_hash):
        self.root = Path(root); self.run_hash = run_hash
    def path(self, unit):
        return self.root / (unit.replace("/", "__") + ".json")
    def get(self, unit):
        p = self.path(unit)
        if not p.exists():
            return None
        rec = json.loads(p.read_text())
        if rec["run_hash"] != self.run_hash:
            raise LockError(f"stale result for {unit}: made with a different config/code version")
        return rec
    def put(self, unit, status, payload=None, error=None, seconds=None):
        old = self.get(unit)
        rec = dict(unit=unit, status=status, payload=payload, error=error, run_hash=self.run_hash, seconds=seconds,
                   attempts=(old["attempts"] if old else 0) + 1)
        atomic_write_text(self.path(unit), json.dumps(rec, sort_keys=True))
        return rec
    def run(self, unit, fn, budget=None, estimate_s=120.0):
        """run fn() once. fn returns (status, payload). Errors are recorded, never scored."""
        rec = self.get(unit)
        if rec and (rec["status"] in Status.DONE or rec["status"] == Status.ALGO_ERROR):
            return rec
        if budget is not None and not budget.can_start(estimate_s):
            raise BudgetStop(unit)
        t0 = time.monotonic()
        try:
            status, payload = fn()
        except (BudgetStop, AccessRefused, ConfigError, GateError, MemoryGuard):
            raise                          # stops the whole run; nothing is recorded for this unit
        except UfdError as e:
            return self.put(unit, e.status, error=f"{type(e).__name__}: {e}"[:2000], seconds=time.monotonic() - t0)
        except Exception as e:                       # unknown failure is still a failure
            return self.put(unit, Status.ALGO_ERROR, error=f"{type(e).__name__}: {e}"[:2000],
                            seconds=time.monotonic() - t0)
        return self.put(unit, status, payload=payload, seconds=time.monotonic() - t0)
