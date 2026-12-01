"""Structured errors. UNTESTED.
A failure is never turned into a score. Unit status is one of Status.*."""
class Status:
    OK = "OK"                    # algorithm ran to completion (score may legitimately be 0 / no peaks)
    NO_COVERAGE = "NO_COVERAGE"  # verified: the survey has no data there
    FETCH_ERROR = "FETCH_ERROR"  # server/transport/completeness problem; retried on resume
    ALGO_ERROR = "ALGO_ERROR"    # code failed; NOT retried automatically
    DONE = (OK, NO_COVERAGE)

class UfdError(Exception):
    status = Status.ALGO_ERROR

class FetchError(UfdError):
    status = Status.FETCH_ERROR

class IncompleteDownload(FetchError):
    """row count differs from the server's COUNT(*)"""

class AccessRefused(UfdError):
    """HTTP 401/403: reported to the user, never retried or worked around"""

class DepthError(UfdError):
    pass

class ConfigError(UfdError):
    pass

class LockError(UfdError):
    pass

class GateError(UfdError):
    pass

class MemoryGuard(UfdError):
    pass

class BudgetStop(Exception):
    """not an error: the run stops cleanly and resumes later"""
