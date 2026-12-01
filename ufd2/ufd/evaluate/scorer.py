"""Match blind-chain output to injected truth (Gate D). UNTESTED."""
from .. import tiles, decision

def passing_near(records, ra, dec, radius_arcmin, rule, th):
    return any(rule(r, th) and tiles.sep_arcmin(ra, dec, r["ra"], r["dec"]) <= radius_arcmin
               for r in decision.eligible(records))

def recovered(injected_records, control_records, truth, th, radius_arcmin=6.0):
    """recovered only if the place does NOT already pass without the fake galaxy"""
    out = {}
    for name, rule in (("baseline", decision.passes_baseline), ("new", decision.passes_new)):
        out[name] = bool(passing_near(injected_records, truth["ra"], truth["dec"], radius_arcmin, rule, th)
                         and not passing_near(control_records, truth["ra"], truth["dec"], radius_arcmin, rule, th))
    return out
