"""Stage 7 labels. There is no 'confirmed' label in this pipeline. UNTESTED."""
import enum

class Label(enum.Enum):
    REJECTED = "rejected"
    INCONCLUSIVE = "inconclusive"
    CANDIDATE = "candidate"

def label(rec, passed, hostile_verdict, artifact_reason=None):
    """returns (Label, reason). Known objects are listed separately by the caller."""
    if rec["vetoed"]:
        return Label.REJECTED, "; ".join(rec.get("veto_reasons", []))
    if artifact_reason:
        return Label.REJECTED, "documented image artifact: " + artifact_reason
    if not passed:
        return Label.INCONCLUSIVE, "below the calibrated rule"
    if hostile_verdict is None or not hostile_verdict["complete"]:
        return Label.INCONCLUSIVE, "hostile checks unfinished"
    if hostile_verdict["downgrade"]:
        return Label.INCONCLUSIVE, "unstable under: " + ", ".join(hostile_verdict["failed"])
    return Label.CANDIDATE, "passes the rule; a candidate is not a discovery and not a confirmed galaxy"
