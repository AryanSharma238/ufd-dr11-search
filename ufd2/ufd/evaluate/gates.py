"""Gate arithmetic and receipts. Any incomplete input gives UNFINISHED, never pass. UNTESTED."""
import json
import numpy as np
from .. import stats, decision
from ..errors import GateError
from ..state import atomic_write_text

PASS, FAIL, UNFINISHED = "PASS", "FAIL", "UNFINISHED"

def agreement_pass(scores, thr):
    return bool(scores[0] > thr["gr"] and scores[1] > thr["gi"] and scores[2] > thr["sig"])

def gate_b_survey(cases, thr, gcfg):
    """cases: unit records for one survey, exactly n_per_survey of them"""
    n = gcfg["n_per_survey"]
    ok = [c["payload"] for c in cases if c and c["status"] == "OK"]
    if len(cases) != n or len(ok) != n:
        return dict(status=UNFINISHED, completed=len(ok), needed=n)
    pub = np.array([c["pub"] for c in ok]); mine = np.array([c["with"] for c in ok])
    pp = np.array([agreement_pass(x, thr) for x in pub]); mp = np.array([agreement_pass(x, thr) for x in mine])
    k = int((pp == mp).sum()); lo, hi = stats.wilson(k, n)
    res = dict(n=n, agree=k, agreement=k / n, wilson=[lo, hi], paper_passes=int(pp.sum()), mine_passes=int(mp.sum()),
               missed_passes=int((pp & ~mp).sum()), extra_passes=int((~pp & mp).sum()),
               control_passes=int(sum(agreement_pass(c["without"], thr) for c in ok)))
    checks = {"agreement_wilson_low": lo >= gcfg["wilson_low_min"]}
    for j, name in enumerate(("gr", "gi", "sig")):
        use = pub[:, j] >= 3
        if name == "sig":
            use &= pub[:, j] < 37.4
        ratio = float(np.median(mine[use, j] / pub[use, j])) if use.any() else None
        res[f"median_ratio_{name}"] = ratio; res[f"n_ratio_{name}"] = int(use.sum())
        checks[f"ratio_{name}"] = ratio is not None and gcfg["ratio_range"][0] <= ratio <= gcfg["ratio_range"][1]
    base = pub[:, 2] >= 3
    zero = float((mine[base, 2] == 0).mean()) if base.any() else None
    res["simple_zero_fraction"] = zero
    checks["zeros"] = zero is not None and zero <= gcfg["zero_frac_max"]
    t = np.array([thr["gr"], thr["gi"], thr["sig"]])
    near = (np.abs(pub / t - 1) <= 0.2).any(axis=1)
    res["near_threshold"] = dict(n=int(near.sum()), agree=int((pp[near] == mp[near]).sum()))
    res["checks"] = checks; res["status"] = PASS if all(checks.values()) else FAIL
    return res

def block_counts(records, tiles_in_set, tile_area, tile_block, rule, th, merge_arcmin):
    """events and unmasked area per block"""
    ev = decision.passing_places(records, rule, th, merge_arcmin)
    blocks = sorted({tile_block[t] for t in tiles_in_set})
    area = [sum(tile_area[t] for t in tiles_in_set if tile_block[t] == b) for b in blocks]
    count = [sum(1 for r in ev if tile_block[r["tile"]] == b) for b in blocks]
    return count, area

def gate_c(cal_records, ver_records, ver_complete, cal_complete, ver_tiles, tile_area, tile_block, search_area, cfg):
    if not (cal_complete and ver_complete):
        return dict(status=UNFINISHED)
    d = cfg["decision"]
    th = decision.calibrate(cal_records, d)
    res = dict(thresholds=th, chains={})
    for name, rule in (("baseline", decision.passes_baseline), ("new", decision.passes_new)):
        count, area = block_counts(ver_records, ver_tiles, tile_area, tile_block, rule, th, d["candidate_merge_arcmin"])
        r = stats.expected_false_upper(count, area, search_area)
        r["pass"] = r["upper95"] <= cfg["gates"]["C"]["max_expected_false_95"]
        res["chains"][name] = r
    res["status"] = PASS if res["chains"]["baseline"]["pass"] else FAIL
    return res

def gate_d(results, complete, gate_c_result, cfg):
    """results: [{baseline: bool, new: bool, block: int}] for every preregistered injection"""
    g = cfg["gates"]["D"]
    if not complete or len(results) != g["n_injections"] or gate_c_result.get("status") != PASS:
        return dict(status=UNFINISHED, n=len(results))
    pg = stats.paired_gain([r["baseline"] for r in results], [r["new"] for r in results],
                           [r["block"] for r in results], g["n_boot"], g["seed"])
    c = gate_c_result["chains"]
    checks = dict(new_passes_gate_c=c["new"]["pass"], no_more_null_events=c["new"]["k"] <= c["baseline"]["k"],
                  gain_at_least_min=pg["gain"] >= g["min_gain"], ci_lower_above_zero=pg["low"] > 0)
    return dict(status=PASS if all(checks.values()) else FAIL, gain=pg, checks=checks,
                baseline_recovery=float(np.mean([r["baseline"] for r in results])),
                new_recovery=float(np.mean([r["new"] for r in results])))

def write_receipt(path, gate, result, run_hash):
    atomic_write_text(path, json.dumps(dict(gate=gate, run_hash=run_hash, result=result), indent=1))

def require_receipt(path, gate, run_hash, allowed=(PASS,)):
    try:
        rec = json.loads(open(path).read())
    except FileNotFoundError:
        raise GateError(f"gate {gate} has not been run")
    if rec["run_hash"] != run_hash:
        raise GateError(f"gate {gate} receipt belongs to a different version")
    if rec["result"]["status"] not in allowed:
        raise GateError(f"gate {gate} status is {rec['result']['status']}: STOP")
    return rec["result"]
