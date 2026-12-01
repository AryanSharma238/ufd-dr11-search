"""JSON-lines logging. UNTESTED."""
import json, time
from pathlib import Path

class Log:
    def __init__(self, path):
        self.path = Path(path); self.path.parent.mkdir(parents=True, exist_ok=True)
    def event(self, kind, **kw):
        rec = dict(t=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), kind=kind, **kw)
        with self.path.open("a") as f:
            f.write(json.dumps(rec, default=str) + "\n")
        print(kind, " ".join(f"{k}={v}" for k, v in kw.items()), flush=True)
