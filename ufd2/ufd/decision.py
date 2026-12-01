"""Stage 5: simple rules, thresholds set ONLY on the calibration set. UNTESTED.
Record: {id, s0, E (float or None), vetoed (bool), known (list)}."""
from .errors import GateError
from . import seeds

def eligible(records):
    """vetoed and known objects are removed identically from every set"""
    return [r for r in records if not r["vetoed"] and not r["known"]]

def threshold_for(values, max_events, floor):
    """smallest t >= floor such that no more than max_events values are strictly above t"""
    v = sorted(values, reverse=True)
    return float(floor) if len(v) <= max_events else float(max(floor, v[max_events]))

def places(records, radius_arcmin):
    """eligible records grouped by sky position; the strongest s0 is first in each group"""
    return seeds.group_by_separation(eligible(records), radius_arcmin, "s0")

def passing_places(records, rule, th, radius_arcmin):
    """one entry per place where ANY eligible record passes. Rule first, then counting, so that
    null counts, injection recovery and the search report all use the same logic."""
    out = []
    for g in places(records, radius_arcmin):
        ok = [r for r in g if rule(r, th)]
        if ok:
            out.append(dict(ok[0], members=len(g)))
    return out

def calibrate(cal_records, dcfg):
    radius = dcfg["candidate_merge_arcmin"]; floor = dcfg["s0_floor"]
    groups = places(cal_records, radius)
    s = [g[0]["s0"] for g in groups]
    t_base = threshold_for(s, dcfg["max_events_cal_baseline"], floor)
    t_high = threshold_for(s, dcfg["max_events_cal_high"], floor)
    low = []                       # one value per place: its best E among records in the low band
    for g in groups:
        if g[0]["s0"] <= t_high:
            e = [r["E"] for r in g if r["s0"] > floor and r["E"] is not None]
            if e:
                low.append(max(e))
    e_cut = threshold_for(low, dcfg["max_events_cal_low"], dcfg["e_min"])
    out = dict(floor=floor, t_base=t_base, t_high=t_high, e_cut=e_cut)
    if len(passing_places(cal_records, passes_new, out, radius)) > dcfg["max_events_cal_high"] + dcfg["max_events_cal_low"]:
        raise GateError("calibration produced more events than allowed")
    return out

def passes_baseline(r, th):
    return r["s0"] > th["t_base"]

def passes_new(r, th):
    if r["s0"] > th["t_high"]:
        return True
    return th["floor"] < r["s0"] <= th["t_high"] and r["E"] is not None and r["E"] > th["e_cut"]
