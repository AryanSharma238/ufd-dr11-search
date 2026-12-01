"""Turn simple peaks into a deterministic work list; merge candidates. UNTESTED."""
import numpy as np
from . import tiles

def group_by_separation(items, radius_arcmin, score_key):
    """greedy: strongest first; an item within radius of a group's first item joins it. Order-independent."""
    order = sorted(items, key=lambda p: (-p[score_key], p["ra"], p["dec"], p.get("dm", 0.0)))
    groups = []
    for p in order:
        for g in groups:
            if tiles.sep_arcmin(p["ra"], p["dec"], g[0]["ra"], g[0]["dec"]) < radius_arcmin:
                g.append(p)
                break
        else:
            groups.append([p])
    return groups

def merge_by_separation(items, radius_arcmin, score_key):
    return [dict(g[0], members=len(g)) for g in group_by_separation(items, radius_arcmin, score_key)]

def work_list(peaks, loose_sig, merge_arcmin):
    good = [p for p in peaks if np.isfinite(p["sig"]) and p["sig"] >= loose_sig]
    return merge_by_separation(good, merge_arcmin, "sig")
