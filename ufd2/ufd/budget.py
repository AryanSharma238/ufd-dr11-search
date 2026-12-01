"""Time and memory guards. UNTESTED."""
import resource, signal, sys, time
from .errors import BudgetStop, MemoryGuard

class Budget:
    def __init__(self, max_seconds, hard_seconds=None, clock=time.monotonic):
        self.clock = clock; self.t0 = clock(); self.max_seconds = max_seconds
        if hard_seconds:
            signal.signal(signal.SIGALRM, self._alarm); signal.alarm(int(hard_seconds))
    def _alarm(self, *_):
        sys.stderr.write("hard time limit reached; unfinished unit is discarded\n")
        raise SystemExit(75)           # SystemExit is not caught by Ledger.run
    def elapsed(self):
        return self.clock() - self.t0
    def can_start(self, estimate_s):
        return self.elapsed() + estimate_s <= self.max_seconds

def peak_rss_gb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / (1024 ** 2 if sys.platform != "darwin" else 1024 ** 3)

def check_memory(limit_gb):
    if peak_rss_gb() > limit_gb:
        raise MemoryGuard(f"peak RSS {peak_rss_gb():.2f} GB > {limit_gb} GB")
