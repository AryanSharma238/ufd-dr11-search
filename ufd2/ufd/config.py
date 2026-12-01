"""Load the single config file. UNTESTED."""
import hashlib, json, os
from pathlib import Path
import yaml
from .errors import ConfigError

def load(path):
    cfg = yaml.safe_load(Path(path).read_text())
    run = cfg["run"]
    if not (0 < run["max_seconds"] <= 1700 and run["max_seconds"] < run["hard_seconds"] <= 1790):
        raise ConfigError("run budget must keep every run under 30 minutes")
    if cfg["search_survey"] not in cfg["surveys"]:
        raise ConfigError("unknown search_survey")
    floor = cfg["simple"]["loose_sig"] / cfg["surveys"][cfg["search_survey"]]["thresholds"]["sig"]
    if abs(floor - cfg["decision"]["s0_floor"]) > 1e-9:
        raise ConfigError("decision.s0_floor must equal loose_sig / sig threshold")
    cfg["_path"] = str(Path(path).resolve())
    return cfg

def use_isochrones(cfg):
    """point ugali at the configured star models. The config wins over any inherited variable.
    Must be called before the first ugali import on every code path (found missing on real data, v0.1.0)."""
    if cfg["paths"].get("ugali_dir"):
        os.environ["UGALIDIR"] = str(cfg["paths"]["ugali_dir"])

def science_hash(cfg):
    """hash of everything that can change a result (not paths or network settings)"""
    keep = {k: v for k, v in cfg.items() if k not in ("paths", "network", "run", "_path")}
    return hashlib.sha256(json.dumps(keep, sort_keys=True).encode()).hexdigest()

def require(cfg, *keys):
    for k in keys:
        if cfg["paths"].get(k) in (None, ""):
            raise ConfigError(f"paths.{k} is not set")
