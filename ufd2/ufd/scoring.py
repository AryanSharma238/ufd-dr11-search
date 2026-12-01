"""Continuous form of the three-cut rule. UNTESTED."""
import numpy as np

def s0(gr, gi, sig, thr):
    """min over (score / paper threshold). s0 > 1 is exactly the paper's three-way AND."""
    vals = (gr, gi, sig)
    if any(v is None or not np.isfinite(v) for v in vals):
        raise ValueError("s0 is undefined when any score is missing; this is a failure, not zero")
    return float(min(gr / thr["gr"], gi / thr["gi"], sig / thr["sig"]))
