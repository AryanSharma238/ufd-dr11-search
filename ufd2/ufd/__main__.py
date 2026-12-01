"""Command line:  python -m ufd <command> [--config F] [--lock V]    UNTESTED."""
import argparse, sys
from pathlib import Path
from . import config, locks
from .errors import UfdError, BudgetStop

ROOT = Path(__file__).resolve().parents[1]
STAGES = ["assign-sets", "fetch-plan", "gate-a", "regression", "gate-b", "calibrate", "gate-c", "gate-d", "bench", "preregister",
          "search", "report"]

def preflight(cfg):
    """offline: reports what is missing; downloads and runs nothing"""
    import importlib.metadata as md
    bad = 0
    for line in (ROOT / "requirements.lock").read_text().splitlines():
        if "==" in line and not line.startswith("#"):
            name, ver = line.split("==")
            try:
                have = md.version(name)
            except md.PackageNotFoundError:
                have = None
            if have != ver:
                bad += 1; print(f"package {name}: need {ver}, have {have}")
    for key, val in cfg["paths"].items():
        if key not in ("work_dir", "official_mask", "footprint_column"):
            if not val or not Path(val).exists():
                bad += 1; print(f"paths.{key}: missing ({val})")
    print("preflight problems:", bad)
    return 1 if bad else 0

def main(argv=None):
    ap = argparse.ArgumentParser(prog="ufd")
    ap.add_argument("command", choices=["preflight", "lock", "verify-lock"] + STAGES)
    ap.add_argument("--config", default=str(ROOT / "config/pipeline.yaml"))
    ap.add_argument("--lock", help="lock version name")
    ap.add_argument("--reason", help="why this lock version is being made")
    ap.add_argument("--allow-download", action="store_true", help="only after the user approved the listed files")
    ap.add_argument("--halo-sigma", type=float, help="gate-d sensitivity run (report only)")
    a = ap.parse_args(argv)
    try:
        cfg = config.load(a.config)
        if a.command == "preflight":
            return preflight(cfg)
        if not a.lock:
            ap.error("--lock is required")
        if a.command == "lock":
            if not a.reason:
                ap.error("--reason is required")
            print(locks.create(ROOT, cfg, a.lock, a.reason)["run_hash"]); return 0
        if a.command == "verify-lock":
            locks.verify(ROOT, cfg, a.lock); print("lock matches"); return 0
        from . import pipeline as p
        ctx = p.Context(a.config, a.lock, a.allow_download, timed=True)
        table = {"assign-sets": p.assign_sets, "fetch-plan": p.fetch_plan, "regression": p.regression,
                 "gate-a": p.gate_a, "gate-b": p.gate_b, "calibrate": p.calibrate,
                 "gate-c": p.gate_c, "bench": p.bench, "preregister": p.preregister, "search": p.search,
                 "report": p.hostile_and_report}
        if a.command == "gate-d":
            p.gate_d(ctx, a.halo_sigma)
        else:
            table[a.command](ctx)
        return 0
    except BudgetStop as e:
        print(f"time budget reached before unit {e}; run the same command again to resume"); return 75
    except UfdError as e:
        print(f"{type(e).__name__}: {e}", file=sys.stderr); return 2

if __name__ == "__main__":
    sys.exit(main())
