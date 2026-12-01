"""Stage orchestration and gate order. UNTESTED.
Order: lock -> assign-sets -> gate A -> gate B -> calibrate (C) -> gate C (V) -> hosts + gate D -> bench
       -> preregister -> search (once) -> hostile + report."""
import glob, json, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd
from . import config, locks, tiles, fetch, sources, chain, coverage, vetoes, decision, sky_sets, hostile, report
from .errors import GateError, ConfigError, Status, BudgetStop, AccessRefused, MemoryGuard
from .state import Ledger, atomic_write_text, sha256_file
from .budget import Budget
from .logs import Log
from .evaluate import gates, samples, replication, scorer
from .inject import fakes, gaia_fakes
from .inject.source import InjectedSource

ROOT = Path(__file__).resolve().parents[1]

class Context:
    def __init__(self, cfg_path, lock_version, allow_download=False, timed=True):
        self.cfg = config.load(cfg_path)
        self.lock = locks.verify(ROOT, self.cfg, lock_version)
        self.lock_version = lock_version; self.run_hash = self.lock["run_hash"]
        work = Path(self.cfg["paths"]["work_dir"])
        self.work = work if work.is_absolute() else ROOT / work
        self.out = self.work / self.run_hash[:16]
        self.ledger = Ledger(self.out / "units", self.run_hash)
        self.log = Log(self.out / "log.jsonl")
        r = self.cfg["run"]
        self.budget = Budget(r["max_seconds"], r["hard_seconds"] if timed else None)
        n = self.cfg["network"]
        self.transport = fetch.TapTransport(n["tap_url"], n["timeout_s"], n["retries"], n["retry_wait_s"],
                                            allowed=bool(n["allow_download"] and allow_download))

    def source(self, survey):
        cache = self.work / "cache"          # data cache is shared; every file is checksummed
        return sources.RealSource(fetch.TileStore(cache / "stars", survey, self.cfg, self.transport),
                                  sources.GaiaStore(cache / "gaia", survey, self.cfg, self.transport))

    def receipt(self, gate):
        return self.out / "receipts" / f"gate_{gate}.json"

    def need(self, gate, allowed=("PASS",)):
        return gates.require_receipt(self.receipt(gate), gate, self.run_hash, allowed)

    def read(self, name):
        p = self.out / name
        if not p.exists():
            raise GateError(f"missing {name}: earlier step not done")
        return json.loads(p.read_text())

    def write_once(self, name, obj):
        p = self.out / name
        if p.exists():
            if json.loads(p.read_text()) != json.loads(json.dumps(obj)):
                raise GateError(f"{name} exists with different content; it is frozen")
            return
        atomic_write_text(p, json.dumps(obj, indent=1))

    def veto_inputs(self):
        return vetoes.load_mask(self.cfg), vetoes.load_known(self.cfg)

def dev_cases():
    return pd.read_csv(ROOT / "data/dev_injection_cases.csv")

def used_rows(survey):
    d = dev_cases()
    return set(int(x) for x in d[d.survey == survey].row)

# ---------------- sets ----------------
def assign_sets(ctx):
    cfg = ctx.cfg
    config.require(cfg, "census_data", "footprint_map", "extra_dev_positions", "known_objects")
    import healpy as hp, fitsio
    mask = vetoes.load_mask(cfg)
    col = cfg["paths"].get("footprint_column")
    foot = fitsio.read(cfg["paths"]["footprint_map"])[col].ravel() if col else hp.read_map(cfg["paths"]["footprint_map"])
    if len(foot) != len(mask):
        foot = hp.ud_grade(foot.astype(float), hp.npix2nside(len(mask)))
    sims = {s: fakes.sims_table(cfg, s) for s in cfg["surveys"]}
    dev = pd.concat([sky_sets.dev_positions(cfg, ROOT),
                     sky_sets.injection_dev_positions(sims, dev_cases())], ignore_index=True)
    table = sky_sets.eligible_tiles(cfg, sky_sets.good_fraction(foot, mask, cfg["vetoes"]["mask_bad_bits"]), dev)
    sets = sky_sets.assign(cfg, table)
    sets["tile_info"] = {str(int(r.tile)): dict(block=int(r.block), area=float(r.area)) for r in table.itertuples()}
    ctx.write_once("sets.json", sets)
    ctx.log.event("sets", **{k: f"{len(sets[k]['tiles'])} tiles {sets[k]['area']:.0f} deg2" for k in "SCVH"})

# ---------------- tiles ----------------
def run_tiles(ctx, name):
    """returns (complete, records) for set C, V, H or S. Safe to call again to resume."""
    sets = ctx.read("sets.json"); survey = ctx.cfg["search_survey"]
    mask, known = ctx.veto_inputs(); src = ctx.source(survey)
    records, complete = [], True
    for t in sets[name]["tiles"]:
        res = chain.run_tile(ctx.cfg, survey, src, t, ctx.ledger, mask, known, ctx.budget, prefix=f"{name}/")
        complete &= res["complete"]; records += res["records"]
        if not res["complete"]:
            ctx.log.event("tile_incomplete", set=name, tile=t, status=res["status"])
    return complete, records

def tile_maps(sets):
    info = sets["tile_info"]
    return ({int(k): v["area"] for k, v in info.items()}, {int(k): v["block"] for k, v in info.items()})

# ---------------- gates ----------------
def gate_a(ctx):
    xml = ctx.out / "gate_a.xml"
    p = subprocess.run([sys.executable, "-m", "pytest", "-q", str(ROOT / "tests"), f"--junitxml={xml}"],
                       cwd=ROOT, timeout=ctx.cfg["run"]["max_seconds"], capture_output=True, text=True)
    import xml.etree.ElementTree as ET
    suite = ET.parse(xml).getroot(); suite = suite if suite.tag == "testsuite" else suite[0]
    n, f, e, s = (int(suite.get(k, 0)) for k in ("tests", "failures", "errors", "skipped"))
    status = gates.FAIL if (f or e or p.returncode) else gates.UNFINISHED if (s or not n) else gates.PASS
    gates.write_receipt(ctx.receipt("A"), "A", dict(status=status, tests=n, failures=f, errors=e, skipped=s), ctx.run_hash)
    ctx.log.event("gate_a", status=status, tests=n, failures=f, errors=e, skipped=s)

def gate_b(ctx):
    ctx.need("A"); cfg = ctx.cfg; g = cfg["gates"]["B"]; result = {}
    sets = ctx.read("sets.json")
    reserved = {t for k in "SCVH" for t in sets[k]["tiles"]}      # never look at reserved sky here
    plan = {}
    for s in cfg["surveys"]:
        table = fakes.sims_table(cfg, s)
        plan[s] = samples.gate_b_rows(table, used_rows(s), g["n_per_survey"], g["seed"],
                                      allowed=samples.outside_tiles(table, reserved))
    ctx.write_once("gate_b_plan.json", plan)
    for survey, rows in plan.items():
        table = fakes.sims_table(cfg, survey); src = ctx.source(survey)
        recs = [ctx.ledger.run(f"gateb/{survey}/{k}", replication.case_unit(cfg, survey, src, k, table),
                               ctx.budget, 300.0) for k in rows]
        result[survey] = gates.gate_b_survey(recs, cfg["surveys"][survey]["thresholds"], g)
        if survey == "DELVE_DR3":      # reported only: the paper's text also states SIG > 6.0
            result["DELVE_DR3_alt_sig6.0_report_only"] = gates.gate_b_survey(
                recs, cfg["surveys"][survey]["thresholds_alt"], g)
    states = [result[s]["status"] for s in plan]
    status = gates.UNFINISHED if gates.UNFINISHED in states else gates.FAIL if gates.FAIL in states else gates.PASS
    gates.write_receipt(ctx.receipt("B"), "B", dict(status=status, surveys=result), ctx.run_hash)
    ctx.log.event("gate_b", status=status)

def regression(ctx):
    """all listed objects again. DEVELOPMENT data: a regression report, never evidence of performance."""
    ctx.need("A"); cfg = ctx.cfg
    pub = pd.read_csv(ROOT / "data/published_scores.csv")
    pos = pd.read_csv(ROOT / "data/dev_positions.csv").set_index("key")
    rows = []
    for o in pub.itertuples():
        p = pos.loc[o.key]; src = ctx.source(o.survey)
        u = ctx.ledger.run(f"regression/{o.survey}/{o.key}",
                           replication.object_unit(cfg, o.survey, src, float(p.ra_deg), float(p.dec_deg),
                                                   float(p.distance_modulus),
                                                   [o.pub_gr, o.pub_gi, o.pub_sig]), ctx.budget, 400.0)
        thr = cfg["surveys"][o.survey]["thresholds"]; row = dict(key=o.key, survey=o.survey, status=u["status"])
        if u["status"] == Status.OK:
            row.update(u["payload"], paper_pass=gates.agreement_pass(u["payload"]["pub"], thr),
                       mine_pass=gates.agreement_pass(u["payload"]["mine"], thr))
        rows.append(row)
    done = [r for r in rows if r["status"] == Status.OK]
    summary = dict(listed=len(rows), completed=len(done), unfinished=len(rows) - len(done),
                   same_pass_fail=sum(r["paper_pass"] == r["mine_pass"] for r in done), rows=rows)
    atomic_write_text(ctx.out / "regression.json", json.dumps(summary, indent=1))

def fetch_plan(ctx):
    """offline: which tiles each stage needs and which are already cached. Downloads nothing.
    Needs sets.json. Sizes are ESTIMATES (about 4.5 MB per star tile)."""
    cfg = ctx.cfg; sets = ctx.read("sets.json"); survey = cfg["search_survey"]
    # a cone around any seed in a tile lies inside this wider disc
    pad = cfg["ugali"]["roi_radius_deg"]
    plan = {}
    for name in "CVHS":
        need = set()
        for t in sets[name]["tiles"]:
            need |= set(tiles.input_tiles(t))
            _, _, rad = fetch.enclosing_circle(t, margin_deg=0.0)
            need |= set(tiles.cone_tiles(*tiles.center(t), rad + pad))
        cached = {t for t in need if (ctx.work / "cache" / "stars" / survey / f"{t}.npz").exists()}
        plan[name] = dict(survey=survey, tiles=sorted(need), n=len(need), missing=sorted(need - cached),
                          estimated_star_MB_missing=round(4.5 * len(need - cached), 1))
    allt = set().union(*(set(v["missing"]) for v in plan.values()))
    plan["total_unique_missing_S_C_V_H"] = dict(n=len(allt), estimated_star_MB=round(4.5 * len(allt), 1),
        note="ESTIMATE; excludes Gate B, regression and Gaia files. Ask the user before downloading.")
    atomic_write_text(ctx.out / "fetch_plan.json", json.dumps(plan, indent=1))
    print(json.dumps(plan["total_unique_missing_S_C_V_H"]))

def calibrate(ctx):
    ctx.need("B")
    complete, records = run_tiles(ctx, "C")
    if not complete:
        ctx.log.event("calibrate", status="UNFINISHED"); return
    d = ctx.cfg["decision"]
    ctx.write_once("results_C.json", records)
    ctx.write_once("thresholds.json", decision.calibrate(records, d))

def gate_c(ctx):
    ctx.need("B"); th = ctx.read("thresholds.json")          # frozen BEFORE any V tile is run
    complete, ver = run_tiles(ctx, "V")
    if not complete:
        ctx.log.event("gate_c", status="UNFINISHED"); return
    ctx.write_once("results_V.json", ver)
    sets = ctx.read("sets.json"); area, block = tile_maps(sets)
    res = gates.gate_c(ctx.read("results_C.json"), ver, True, True, sets["V"]["tiles"], area, block,
                       sets["S"]["area"], ctx.cfg)
    if res["thresholds"] != th:
        raise GateError("thresholds changed after verification started")
    gates.write_receipt(ctx.receipt("C"), "C", res, ctx.run_hash)
    ctx.log.event("gate_c", status=res["status"])

def injection_plan(ctx):
    """private truth file. Hosts and positions are fixed by seed before any host is searched."""
    import healpy as hp
    cfg = ctx.cfg; g = cfg["gates"]["D"]; survey = cfg["search_survey"]
    sets = ctx.read("sets.json"); table = fakes.sims_table(cfg, survey)
    b_rows = set(ctx.read("gate_b_plan.json")[survey])
    rows = samples.gate_d_rows(table, used_rows(survey) | b_rows, g["n_injections"], g["tsgr_range"], g["seed"])
    rng = np.random.default_rng(g["seed"]); hosts = [int(t) for t in rng.permutation(sets["H"]["tiles"])]
    mask = vetoes.load_mask(cfg); nside = hp.npix2nside(len(mask)); plan = []
    for n, row in enumerate(rows):
        tile = hosts[n % len(hosts)]
        nest = hp.ring2nest(32, tile); k = (nside // 32) ** 2
        pix = hp.nest2ring(nside, np.arange(nest * k, (nest + 1) * k))
        pix = pix[(mask[pix].astype(int) & cfg["vetoes"]["mask_bad_bits"]) == 0]
        ra, dec = hp.pix2ang(nside, rng.permutation(pix)[:200], lonlat=True)
        plan.append(dict(id=tiles.hash_key("inj", f"{g['seed']}:{n}")[:12], row=row, tile=tile,
                         block=sets["tile_info"][str(tile)]["block"], candidates=list(zip(ra.tolist(), dec.tolist()))))
    ctx.write_once("private_truth_plan.json", plan)
    return plan

def build_injection(ctx, item, table, src, halo_sigma):
    """place on the first candidate pixel covered by real data; returns (source, truth)"""
    cfg = ctx.cfg; survey = cfg["search_survey"]; row = table[item["row"]]
    need = tiles.input_tiles(item["tile"]); real = src.stars(need)
    occ = coverage.occupancy(real.ra.values, real.dec.values, cfg["coverage"]["nside"])
    pos = next(((a, d) for a, d in item["candidates"] if coverage.on_covered_cell(occ, a, d)), None)
    if pos is None:
        raise GateError(f"injection {item['id']}: no covered position (not replaced)")
    ra, dec = pos
    cone_need = tiles.cone_tiles(ra, dec, cfg["ugali"]["roi_radius_deg"])
    d = src.stars(cone_need); near = fetch.cone(d, ra, dec, cfg["ugali"]["roi_radius_deg"])
    lim = {b: coverage.depth10(near[b].values, near["e" + b].values) for b in "gri"}
    all_real = src.stars(sorted(set(need) | set(cone_need)))
    occ_all = coverage.occupancy(all_real.ra.values, all_real.dec.values, cfg["coverage"]["nside"])
    seed = int(item["id"][:8], 16)
    fk = fakes.observed(cfg, survey, row, ra, dec, lim, occ_all, seed)
    dist = 10 ** (float(row["DISTANCE_MODULUS"]) / 5 - 2)
    pm = gaia_fakes.systemic_motion(ra, dec, dist, halo_sigma, np.random.default_rng(seed + 1))
    fg = gaia_fakes.fake_gaia_rows(cfg, fk, near, src.gaia(cone_need), pm, dist, seed + 2)
    return InjectedSource(src, fk, fg), dict(ra=ra, dec=dec, pm=list(pm), dist_kpc=dist, n_fake=len(fk), n_gaia=len(fg))

def gate_d(ctx, halo_sigma=None):
    """halo_sigma set -> sensitivity run (report only, separate receipt)"""
    res_c = ctx.need("C"); th = res_c["thresholds"]; cfg = ctx.cfg; survey = cfg["search_survey"]
    done_h, controls = run_tiles(ctx, "H")
    if not done_h:
        ctx.log.event("gate_d", status="UNFINISHED", reason="host controls"); return
    plan = injection_plan(ctx); table = fakes.sims_table(cfg, survey); src = ctx.source(survey)
    mask, known = ctx.veto_inputs(); out, complete = [], True
    sigma = halo_sigma or cfg["inject"]["halo_sigma_kms"]
    tag = "D" if halo_sigma is None else f"Dsens{int(halo_sigma)}"
    for item in plan:
        key = f"injres/{tag}/{item['id']}"
        done = ctx.ledger.get(key)
        if done:                                   # finished earlier: do not rebuild (resume must make progress)
            out.append(done["payload"]); continue
        if not ctx.budget.can_start(400.0):
            raise BudgetStop(key)
        try:
            inj, truth = build_injection(ctx, item, table, src, sigma)
        except (GateError, AccessRefused, ConfigError, MemoryGuard):
            raise
        except Exception as e:
            ctx.log.event("injection_error", id=item["id"], error=str(e)[:200]); complete = False; continue
        near = lambda q, t=truth: tiles.sep_arcmin(t["ra"], t["dec"], q["ra"], q["dec"]) <= 12.0   # scheduling only
        res = chain.run_tile(cfg, survey, inj, item["tile"], ctx.ledger, mask, known, ctx.budget,
                             prefix=f"{tag}/{item['id']}/", seed_filter=near)
        if not res["complete"]:
            complete = False; continue
        ctrl = [r for r in controls if r["tile"] == item["tile"]]
        rec = scorer.recovered(res["records"], ctrl, truth, th)
        row = dict(id=item["id"], block=item["block"], row=item["row"], **rec, truth=truth,
                   gaia_available=any(r["E"] is not None for r in res["records"]))
        ctx.ledger.put(key, Status.OK, payload=row); out.append(row)
    if complete:
        ctx.write_once(f"results_{tag}.json", out)
    result = gates.gate_d(out, complete, res_c, cfg)
    result["fraction_with_gaia_information"] = float(np.mean([r["gaia_available"] for r in out])) if out else None
    gates.write_receipt(ctx.receipt(tag), tag, result, ctx.run_hash)
    ctx.log.event("gate_d", tag=tag, status=result["status"])

# ---------------- cost, preregistration, search ----------------
def bench(ctx):
    times = {}
    for f in glob.glob(str(ctx.ledger.root / "*.json")):
        r = json.loads(Path(f).read_text())
        if r.get("seconds") is not None:
            times.setdefault(r["unit"].split("/")[0], []).append(r["seconds"])
    if not {"simple", "ugali", "extra"} <= set(times):
        raise GateError("not enough measured units to benchmark")
    summary = {k: dict(n=len(v), median_s=float(np.median(v)), p95_s=float(np.quantile(v, 0.95)),
                       max_s=float(max(v)), total_h=float(sum(v) / 3600)) for k, v in times.items()}
    if any(v["max_s"] > 1500 for v in summary.values()):
        raise GateError("a unit is too long to guarantee runs under 30 minutes: split it (new version)")
    sets = ctx.read("sets.json"); n_s = len(sets["S"]["tiles"])
    null_seconds = 0.0
    for f in glob.glob(str(ctx.ledger.root / "*.json")):
        r = json.loads(Path(f).read_text()); parts = r["unit"].split("/")
        if parts[0] in ("simple", "ugali", "extra") and parts[1] in ("C", "V"):
            null_seconds += r.get("seconds") or 0.0
    n_null = len(sets["C"]["tiles"]) + len(sets["V"]["tiles"])
    ctx.write_once("bench.json", dict(units=summary, search_tiles=n_s,
                                      projected_search_hours=null_seconds / n_null * n_s / 3600,
                                      note="excludes download time already cached and hostile checks"))

def preregister(ctx):
    ctx.need("A"); ctx.need("B"); ctx.need("C"); d = ctx.need("D", allowed=("PASS", "FAIL"))
    ctx.read("bench.json"); sets = ctx.read("sets.json")
    rec = dict(run_hash=ctx.run_hash, lock=ctx.lock_version, search_tiles=sets["S"]["tiles"],
               search_area_deg2=sets["S"]["area"], thresholds=ctx.read("thresholds.json"),
               rule="new" if d["status"] == "PASS" else "baseline",
               receipts={g: sha256_file(ctx.receipt(g)) for g in "ABCD"})
    ctx.write_once("preregistration.json", rec)

def search(ctx):
    pre = ctx.read("preregistration.json")
    for g in "ABCD":
        if sha256_file(ctx.receipt(g)) != pre["receipts"][g]:
            raise GateError(f"receipt {g} changed after preregistration")
    done = ROOT / "locks" / "SEARCH_DONE.json"
    if done.exists():
        raise GateError("the preregistered search has already been completed once")
    complete, records = run_tiles(ctx, "S")
    if not complete:
        ctx.log.event("search", status="UNFINISHED"); return
    ctx.write_once("results_S.json", records)
    atomic_write_text(done, json.dumps(dict(run_hash=ctx.run_hash, lock=ctx.lock_version)))
    ctx.log.event("search", status="COMPLETE", records=len(records))

def hostile_and_report(ctx):
    pre = ctx.read("preregistration.json"); records = ctx.read("results_S.json")
    cfg = ctx.cfg; survey = cfg["search_survey"]; src = ctx.source(survey); th = pre["thresholds"]
    rule = decision.passes_new if pre["rule"] == "new" else decision.passes_baseline
    radius = cfg["decision"]["candidate_merge_arcmin"]
    lines = []
    for r in records:        # every rejected or known object is listed on its own, with its reason
        if r["vetoed"]:
            lines.append(dict(r, label=report.Label.REJECTED.value, reason="; ".join(r.get("veto_reasons", []))
                              + ("; matches known object: " + ", ".join(r["known"]) if r["known"] else "")))
        elif r["known"]:
            lines.append(dict(r, label="known object", reason=", ".join(r["known"])))
    for group in decision.places(records, radius):      # vetoed/known never absorb a clean record
        ok = [r for r in group if rule(r, th)]
        r = dict((ok or group)[0], members=len(group)); passed = bool(ok); verdict = None
        if passed:
            fits = {}
            for name in hostile.variations(cfg):
                for b in ("r", "i"):
                    u = ctx.ledger.run(f"hostile/{r['id']}/{name}/g{b}",
                                       hostile.variation_unit(cfg, survey, src, r, name, b), ctx.budget, 400.0)
                    if u["status"] == Status.OK:
                        fits.setdefault(name, {})[b] = u["payload"]
            verdict = hostile.verdict(cfg, survey, r, fits)
        lab, why = report.label(r, passed, verdict)
        lines.append(dict(r, label=lab.value, reason=why, hostile=verdict))
    atomic_write_text(ctx.out / "dossier.json", json.dumps(lines, indent=1))
