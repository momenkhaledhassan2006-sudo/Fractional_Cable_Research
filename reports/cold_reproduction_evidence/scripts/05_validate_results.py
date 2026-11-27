"""Independent validation of freshly generated numerical results.

Uses ONLY numpy + stdlib (does not import fractional_cable) so that the checks are
independent of the implementation under test.

Usage:
  python 05_validate_results.py <fresh_results_dir> <configs_dir> [<previous_results_dir>] [--json-out file]
"""
from __future__ import annotations

import csv
import json
import math
import sys
from collections import Counter, OrderedDict, defaultdict
from pathlib import Path

import numpy as np
from numpy.polynomial import legendre as L

args = [a for a in sys.argv[1:] if not a.startswith("--")]
json_out = None
if "--json-out" in sys.argv:
    json_out = Path(sys.argv[sys.argv.index("--json-out") + 1])
    args = [a for a in args if a != str(json_out)]
fresh = Path(args[0])
cfg_dir = Path(args[1])
prev = Path(args[2]) if len(args) > 2 else None

summary: dict = OrderedDict()
issues: list[str] = []


def hdr(t: str) -> None:
    print("\n" + "=" * 100 + f"\n{t}\n" + "=" * 100)


def read_csv(p: Path) -> list[dict]:
    with p.open(encoding="utf-8", newline="") as h:
        return list(csv.DictReader(h))


def fnum(s: str | None) -> float | None:
    if s is None or s == "":
        return None
    return float(s)


NUMERIC_COLS = ["alpha", "beta", "t_final", "tau", "rms", "co_rms", "l2_lgl", "co_l2_lgl",
                "l2_area_normalized", "co_l2_area_normalized", "linf", "domain_measure",
                "cpu_seconds", "benchmark_l2_error", "benchmark_co", "rel_diff_rms_vs_benchmark",
                "rel_diff_l2_vs_benchmark", "max_newton_corr", "continuous_residual_lhs_linf",
                "continuous_residual_rhs_printed_linf", "continuous_residual_rhs_consistent_linf"]

# ---------------------------------------------------------------- expected manifest
paper_cfg = json.loads((cfg_dir / "experiments_paper.json").read_text(encoding="utf-8"))
conv_cfg = json.loads((cfg_dir / "convergence_studies.json").read_text(encoding="utf-8"))


def n_pts(e: dict) -> int:
    return len(e["runs"]) if "runs" in e else len(e["M_values"])


exp_primary = sum(n_pts(e) for e in paper_cfg["paper_experiments"])
exp_diag = sum(n_pts(e) for e in paper_cfg["diagnostics"])
exp_temp = sum(n_pts(s) for s in conv_cfg["studies"] if s["study_mode"] == "temporal")
exp_spat = sum(n_pts(s) for s in conv_cfg["studies"] if s["study_mode"] == "spatial")
exp_tables = Counter()
for e in paper_cfg["paper_experiments"]:
    exp_tables[e["table_ref"]] += n_pts(e)


def expected_npz() -> list[str]:
    out = []
    for grp in ("paper_experiments", "diagnostics"):
        for e in paper_cfg[grp]:
            for d in e.get("save_fields_for_degrees", []):
                fk = e.get("field_keys", {})
                if str(d) in fk:
                    out.append(fk[str(d)] + ".npz")
                elif e.get("field_key_prefix"):
                    out.append(f"{e['field_key_prefix']}_M{d}.npz")
                else:
                    out.append(f"{e['experiment_id']}_M{d}.npz")
    return sorted(out)


EXP_NPZ = expected_npz()

# ---------------------------------------------------------------- 1. files & counts
hdr("1. OUTPUT FILES AND ROW COUNTS vs CONFIG MANIFEST")
required = [f"table_{i:02d}.csv" for i in range(3, 15)] + [
    "paper_tables_summary.csv", "paper_tables_summary.json", "diagnostics_summary.csv",
    "diagnostics_summary.json", "convergence_temporal.csv", "convergence_spatial.csv",
    "convergence_studies.json"]
missing_files = [f for f in required if not (fresh / f).is_file()]
print("required files missing:", missing_files)
if missing_files:
    issues.append(f"missing output files: {missing_files}")

P = read_csv(fresh / "paper_tables_summary.csv")
D = read_csv(fresh / "diagnostics_summary.csv")
T = read_csv(fresh / "convergence_temporal.csv")
S = read_csv(fresh / "convergence_spatial.csv")
counts = {"primary": (len(P), exp_primary), "diagnostic": (len(D), exp_diag),
          "temporal": (len(T), exp_temp), "spatial": (len(S), exp_spat)}
for k, (got, exp) in counts.items():
    print(f"  {k:<11} rows: fresh={got:4d}  expected(config)={exp:4d}  {'OK' if got == exp else 'MISMATCH'}")
    if got != exp:
        issues.append(f"{k} row count {got} != {exp}")
tot = sum(v[0] for v in counts.values())
print(f"  TOTAL solver records: {tot} (expected {sum(v[1] for v in counts.values())})")
summary["row_counts"] = {k: {"fresh": v[0], "expected": v[1]} for k, v in counts.items()}
summary["total_records"] = tot
print("  config entries: paper_experiments=%d diagnostics=%d convergence studies=%d"
      % (len(paper_cfg["paper_experiments"]), len(paper_cfg["diagnostics"]), len(conv_cfg["studies"])))

table_rows = {}
for i in range(3, 15):
    rows = read_csv(fresh / f"table_{i:02d}.csv")
    table_rows[i] = rows
    e = exp_tables[f"Table {i}"]
    print(f"  table_{i:02d}.csv rows={len(rows):3d} expected={e:3d} {'OK' if len(rows) == e else 'MISMATCH'}")
    if len(rows) != e:
        issues.append(f"table_{i:02d} rows {len(rows)} != {e}")

npz_found = sorted(p.name for p in (fresh / "fields").glob("*.npz"))
print(f"  NPZ fields: found={len(npz_found)} expected={len(EXP_NPZ)}")
print("    missing:", sorted(set(EXP_NPZ) - set(npz_found)))
print("    unexpected:", sorted(set(npz_found) - set(EXP_NPZ)))
if set(npz_found) != set(EXP_NPZ):
    issues.append("NPZ set mismatch")
summary["npz"] = {"found": len(npz_found), "expected": len(EXP_NPZ)}

# ---------------------------------------------------------------- 2. CSV summary vs tables & JSON
hdr("2. paper_tables_summary.csv vs table_03..14.csv, and CSV vs JSON")
union = [r for i in range(3, 15) for r in table_rows[i]]
key = lambda r: (r["experiment_id"], r["variant_id"], r["degree_M"], r["n_steps"])
pmap = {key(r): r for r in P}
umap = {key(r): r for r in union}
cell_mism = 0
for k in pmap:
    if k not in umap:
        cell_mism += 1
        continue
    for c in pmap[k]:
        if pmap[k][c] != umap[k][c]:
            cell_mism += 1
print(f"  summary keys={len(pmap)} union-of-tables keys={len(umap)} keys only in one: "
      f"{len(set(pmap) ^ set(umap))} cell mismatches={cell_mism}")
if set(pmap) != set(umap) or cell_mism or len(pmap) != len(P):
    issues.append("paper_tables_summary.csv != union of table CSVs")
summary["summary_vs_tables_cell_mismatches"] = cell_mism


def json_vs_csv(jrows: list[dict], crows: list[dict], name: str) -> int:
    bad = 0
    if len(jrows) != len(crows):
        print(f"  {name}: JSON rows {len(jrows)} != CSV rows {len(crows)}")
        return 10**6
    for j, c in zip(jrows, crows):
        for col in NUMERIC_COLS:
            jv, cv = j.get(col), fnum(c.get(col)) if c.get(col) not in ("nan", "inf", "-inf") else None
            if jv is None and cv is None:
                continue
            if (jv is None) != (cv is None):
                bad += 1
                continue
            if not math.isclose(float(jv), float(cv), rel_tol=1e-11, abs_tol=0.0):
                bad += 1
        for col in ("experiment_id", "variant_id", "solver_status"):
            if str(j.get(col)) != c.get(col):
                bad += 1
    print(f"  {name}: JSON rows={len(jrows)} CSV rows={len(crows)} numeric/text mismatches (rel_tol 1e-11, CSV has 12 sig. digits)={bad}")
    return bad


jp = json.loads((fresh / "paper_tables_summary.json").read_text(encoding="utf-8"))
jd = json.loads((fresh / "diagnostics_summary.json").read_text(encoding="utf-8"))
jc = json.loads((fresh / "convergence_studies.json").read_text(encoding="utf-8"))
b = json_vs_csv(jp["rows"], P, "paper_tables_summary")
b += json_vs_csv(jd["rows"], D, "diagnostics_summary")
b += json_vs_csv(jc["temporal_rows"], T, "convergence temporal")
b += json_vs_csv(jc["spatial_rows"], S, "convergence spatial")
if b:
    issues.append(f"JSON vs CSV mismatches: {b}")
summary["json_vs_csv_mismatches"] = b

# ---------------------------------------------------------------- 3. solver status, newton, NaN/inf
hdr("3. SOLVER STATUS, NEWTON ITERATIONS, NaN / Inf")
ALL = {"primary": P, "diagnostic": D, "temporal": T, "spatial": S}
status_tab = {}
for name, rows in ALL.items():
    st = Counter(r["solver_status"] for r in rows)
    status_tab[name] = dict(st)
    hit_max = [r for r in rows if int(r["newton_iters_max"]) >= int(r["newton_max_iter"]) and int(r["newton_iters_total"]) > 0]
    nonlin = [r for r in rows if int(r["newton_iters_total"]) > 0]
    max_corr_bad = [r for r in nonlin if fnum(r["max_newton_corr"]) is not None and fnum(r["max_newton_corr"]) >= fnum(r["newton_tol"])]
    iters = [int(r["newton_iters_max"]) for r in nonlin]
    print(f"  {name:<10} status={dict(st)} | nonlinear rows={len(nonlin)} | newton_iters_max range="
          f"{(min(iters), max(iters)) if iters else '-'} | rows reaching newton_max_iter={len(hit_max)} | "
          f"rows with max_newton_corr>=tol={len(max_corr_bad)}")
    flagged = {id(r): r for r in hit_max + max_corr_bad}
    for r in flagged.values():
        print(f"     ! {r['experiment_id']}/{r['variant_id']} M={r['degree_M']} N={r['n_steps']} iters_max={r['newton_iters_max']} "
              f"max_iter={r['newton_max_iter']} max_corr={r['max_newton_corr']} tol={r['newton_tol']} norm={r['newton_norm']} status={r['solver_status']}")
summary["solver_status"] = status_tab

nonfinite = []
for name, rows in ALL.items():
    for r in rows:
        for col in NUMERIC_COLS:
            v = r.get(col, "")
            if v.lower() in ("nan", "inf", "-inf"):
                nonfinite.append((name, r["experiment_id"], r["variant_id"], r["degree_M"], r["n_steps"], col, v, r["solver_status"]))
print(f"  non-finite numeric CSV cells: {len(nonfinite)}")
for x in nonfinite[:60]:
    print("     ", x)
summary["nonfinite_csv_cells"] = len(nonfinite)
nonconv = [(n, r["experiment_id"], r["variant_id"], r["degree_M"], r["n_steps"], r["solver_status"], r["record_kind"],
            r["reproducibility_status"]) for n, rows in ALL.items() for r in rows if r["solver_status"] != "converged"]
print(f"  rows with solver_status != converged: {len(nonconv)}")
for x in nonconv:
    print("     ", x)
summary["non_converged_rows"] = nonconv

# ---------------------------------------------------------------- 4. CO recomputation
hdr("4. INDEPENDENT RECOMPUTATION OF ALL RECORDED CONVERGENCE ORDERS")


def groups(rows: list[dict]) -> "OrderedDict[tuple, list[dict]]":
    g: "OrderedDict[tuple, list[dict]]" = OrderedDict()
    for r in rows:
        g.setdefault((r["experiment_id"], r["variant_id"], r["record_kind"]), []).append(r)
    return g


co_checked = 0
co_maxdiff = 0.0
co_bad = []
for name, rows in ALL.items():
    for (eid, vid, kind), grp in groups(rows).items():
        Ms = [int(r["degree_M"]) for r in grp]
        Ns = [int(r["n_steps"]) for r in grp]
        temporal = kind == "temporal_convergence" or (len(grp) > 1 and len(set(Ms)) == 1 and len(set(Ns)) > 1)
        res = Ns if temporal else Ms
        for ecol, ccol in (("rms", "co_rms"), ("l2_lgl", "co_l2_lgl"), ("l2_area_normalized", "co_l2_area_normalized")):
            for i in range(1, len(grp)):
                e0, e1, rec = fnum(grp[i - 1][ecol]), fnum(grp[i][ecol]), fnum(grp[i][ccol])
                if e0 is None or e1 is None or not (math.isfinite(e0) and math.isfinite(e1)) or e0 <= 0 or e1 <= 0 or res[i] == res[i - 1]:
                    if rec is not None and math.isfinite(rec):
                        co_bad.append((eid, vid, i, ccol, "recorded CO where none computable"))
                    continue
                mine = math.log(e0 / e1) / math.log(res[i] / res[i - 1])
                if rec is None:
                    co_bad.append((eid, vid, i, ccol, "missing CO"))
                    continue
                co_checked += 1
                d = abs(mine - rec)
                co_maxdiff = max(co_maxdiff, d)
                if d > 1e-9:
                    co_bad.append((eid, vid, i, ccol, mine, rec))
print(f"  CO values recomputed: {co_checked} | max |recomputed - recorded| = {co_maxdiff:.3e} | discrepancies: {len(co_bad)}")
for x in co_bad[:30]:
    print("     ", x)
summary["co_checked"] = co_checked
summary["co_max_abs_diff"] = co_maxdiff
summary["co_discrepancies"] = len(co_bad)
if co_bad:
    issues.append(f"CO discrepancies: {len(co_bad)}")

# Representative convergence orders (temporal: pairwise + LSQ slope; spatial: per-step order & log-linear rate)
hdr("4b. REPRESENTATIVE CONVERGENCE ORDERS RECOMPUTED FROM FRESH ERRORS")
rep = {}
for (eid, vid, kind), grp in groups(T).items():
    N = np.array([int(r["n_steps"]) for r in grp], float)
    e = np.array([float(r["rms"]) for r in grp])
    pair = np.log(e[:-1] / e[1:]) / np.log(N[1:] / N[:-1])
    slope = -np.polyfit(np.log(N), np.log(e), 1)[0]
    rep[eid] = {"N": N.astype(int).tolist(), "rms": e.tolist(), "pairwise_CO": pair.tolist(), "lsq_order": float(slope)}
    print(f"  [temporal] {eid:<24} M={grp[0]['degree_M']:>3} N={N.astype(int).tolist()} rms={['%.4e' % x for x in e]}")
    print(f"             pairwise CO={['%.4f' % x for x in pair]}  least-squares order={slope:.4f}")
for (eid, vid, kind), grp in groups(S).items():
    M = np.array([int(r["degree_M"]) for r in grp], float)
    e = np.array([float(r["rms"]) for r in grp])
    rate = np.log(e[:-1] / e[1:]) / (M[1:] - M[:-1])  # exponential rate per unit degree
    rep[eid] = {"M": M.astype(int).tolist(), "rms": e.tolist(), "exp_rate_per_degree": rate.tolist()}
    print(f"  [spatial ] {eid:<24} N={grp[0]['n_steps']:>3} M={M.astype(int).tolist()} rms={['%.3e' % x for x in e]}")
    print(f"             log-decay per unit M={['%.3f' % x for x in rate]}  (error reduction {e[0]/e[-1]:.2e}x)")
for (eid, vid, kind), grp in groups(P).items():
    M = [int(r["degree_M"]) for r in grp]
    N = [int(r["n_steps"]) for r in grp]
    e = [float(r["rms"]) for r in grp]
    co = [math.log(e[i - 1] / e[i]) / math.log(M[i] / M[i - 1]) for i in range(1, len(e))]
    rep[eid] = {"M": M, "N": N, "rms": e, "CO": co, "table": grp[0]["table_ref"], "status": grp[0]["reproducibility_status"]}
summary["representative_orders"] = rep

# ---------------------------------------------------------------- 5. NPZ recomputation
hdr("5. RAW NPZ FIELDS: FINITENESS + INDEPENDENT METRIC RECOMPUTATION vs CSV")


def lgl_w(n: int) -> np.ndarray:
    M = n - 1
    c = np.zeros(M + 1); c[-1] = 1.0
    x = np.concatenate(([-1.0], np.sort(np.real(L.legroots(L.legder(c)))), [1.0]))
    return 2.0 / (M * (M + 1) * L.legval(x, c) ** 2)


# Compare against the full-precision JSON records (CSV only keeps 12 significant digits).
ALLJ = {"primary": jp["rows"], "diagnostic": jd["rows"], "temporal": jc["temporal_rows"], "spatial": jc["spatial_rows"]}
rows_by_npz = defaultdict(list)
for name, rows in ALLJ.items():
    for r in rows:
        if r.get("field_npz_path"):
            rr = {k: ("" if v is None else str(v)) for k, v in r.items()}
            rows_by_npz[Path(str(r["field_npz_path"]).replace("\\", "/")).name].append((name, rr))
npz_res = []
max_d = defaultdict(float)
for fn in npz_found:
    z = np.load(fresh / "fields" / fn)
    finite = all(np.all(np.isfinite(z[k])) for k in z.files if z[k].dtype.kind == "f")
    ve, vn = z["v_exact"], z["v_num"]
    diff = ve - vn
    rms = float(np.sqrt(np.mean(diff ** 2)))
    linf = float(np.max(np.abs(diff)))
    abs_err_diff = float(np.max(np.abs(np.abs(diff) - z["abs_error"])))
    shapes = z["block_shapes"]
    blocks_w = []
    for sh in shapes:
        wb = np.array(1.0)
        for n in sh:  # tensor-product (C-order) of 1D LGL weights per block
            wb = np.multiply.outer(wb, lgl_w(int(n)))
        blocks_w.append(wb.ravel())
    w = np.concatenate(blocks_w)
    if w.size != ve.size:
        issues.append(f"{fn}: weight count {w.size} != dof {ve.size}")
    jd_ = z["jacobian_det"]
    l2 = None
    meas = None
    if jd_.size:
        pw = w * np.abs(jd_)
        meas = float(pw.sum())
        l2 = float(np.sqrt(np.sum(pw * diff ** 2)))
    matched = rows_by_npz.get(fn, [])
    if not matched:
        issues.append(f"NPZ {fn} not referenced by any CSV row")
    for name, r in matched:
        for lab, mine, col in (("rms", rms, "rms"), ("linf", linf, "linf"), ("l2_lgl", l2, "l2_lgl"), ("domain_measure", meas, "domain_measure")):
            rec = fnum(r[col])
            if mine is None or rec is None:
                continue
            rd = abs(mine - rec) / abs(rec)
            max_d[lab] = max(max_d[lab], rd)
    deg_ok = all(int(z["degree"]) == int(r["degree_M"]) and int(z["n_steps"]) == int(r["n_steps"]) for _, r in matched)
    npz_res.append((fn, int(ve.size), finite, abs_err_diff, len(matched), deg_ok, rms, l2))
    print(f"  {fn:<62} dof={ve.size:6d} finite={finite} |abs_error-|diff||max={abs_err_diff:.1e} rows={len(matched)} "
          f"M/N match={deg_ok} rms={rms:.6e} l2={'-' if l2 is None else '%.6e' % l2}")
print("  max relative diff NPZ-recomputed vs CSV (12 sig. digits):", {k: f"{v:.2e}" for k, v in max_d.items()})
summary["npz_max_rel_diff"] = dict(max_d)
summary["npz_all_finite"] = all(x[2] for x in npz_res)
if not summary["npz_all_finite"]:
    issues.append("non-finite values in NPZ")
if any(v > 1e-10 for v in max_d.values()):
    issues.append(f"NPZ metric recomputation mismatch {dict(max_d)}")

# ---------------------------------------------------------------- 6. benchmark agreement
hdr("6. AGREEMENT WITH PUBLISHED TABLE VALUES (benchmark_l2_error from configs)")
bench = {}
for i in range(3, 15):
    rows = table_rows[i]
    st = Counter(r["reproducibility_status"] for r in rows)
    geo = Counter(r["geometry_status"] for r in rows)
    rr, rl = [], []
    for r in rows:
        bv = fnum(r["benchmark_l2_error"])
        if bv:
            rr.append(abs(float(r["rms"]) - bv) / abs(bv))
            if fnum(r["l2_lgl"]) is not None:
                rl.append(abs(float(r["l2_lgl"]) - bv) / abs(bv))
    # recompute recorded rel diff
    for r in rows:
        bv, rec = fnum(r["benchmark_l2_error"]), fnum(r["rel_diff_rms_vs_benchmark"])
        if bv and rec is not None and abs(abs(float(r["rms"]) - bv) / abs(bv) - rec) > 1e-9:
            issues.append(f"rel_diff_rms recompute mismatch table {i}")
    bench[i] = {"status": dict(st), "geometry": dict(geo), "n_bench": len(rr),
                "max_rel_rms": max(rr) if rr else None, "median_rel_rms": float(np.median(rr)) if rr else None,
                "max_rel_l2": max(rl) if rl else None}
    print(f"  Table {i:2d}: status={dict(st)} geometry={dict(geo)} n_bench={len(rr)} "
          f"max_rel(rms vs paper)={'-' if not rr else '%.3e' % max(rr)} median={'-' if not rr else '%.3e' % np.median(rr)} "
          f"max_rel(l2_lgl vs paper)={'-' if not rl else '%.3e' % max(rl)}")
summary["benchmark"] = bench

# ---------------------------------------------------------------- 7. fresh vs previous
if prev is not None:
    hdr("7. FRESH vs PREVIOUS VERIFIED results/ (excluding cpu_seconds and path columns)")
    EXCL = {"cpu_seconds", "field_npz_path"}
    cmp = {}
    for f in ["paper_tables_summary.csv", "diagnostics_summary.csv", "convergence_temporal.csv", "convergence_spatial.csv"] + [f"table_{i:02d}.csv" for i in range(3, 15)]:
        a, bb = read_csv(fresh / f), read_csv(prev / f)
        am = {key(r): r for r in a}
        bm = {key(r): r for r in bb}
        n_exact = n_diff = 0
        maxrel = 0.0
        diffs = []
        for k in am.keys() & bm.keys():
            for c in am[k]:
                if c in EXCL:
                    continue
                if am[k][c] == bm[k][c]:
                    n_exact += 1
                    continue
                n_diff += 1
                try:
                    x, y = float(am[k][c]), float(bm[k][c])
                    rel = abs(x - y) / max(abs(y), 1e-300)
                    maxrel = max(maxrel, rel)
                    diffs.append((k, c, am[k][c], bm[k][c], rel))
                except ValueError:
                    diffs.append((k, c, am[k][c], bm[k][c], None))
        only = len(am.keys() ^ bm.keys())
        cmp[f] = {"rows_fresh": len(a), "rows_prev": len(bb), "keys_only_in_one": only, "cells_identical": n_exact,
                  "cells_different": n_diff, "max_rel_diff": maxrel}
        print(f"  {f:<28} rows fresh/prev={len(a)}/{len(bb)} keys-only-in-one={only} identical cells={n_exact} "
              f"differing cells={n_diff} max_rel_diff={maxrel:.3e}")
        for d in diffs[:15]:
            print("       ", d)
    summary["fresh_vs_prev_csv"] = cmp
    # NPZ
    nz = {}
    for fn in npz_found:
        pf = prev / "fields" / fn
        if not pf.is_file():
            nz[fn] = "missing in previous"
            continue
        za, zb = np.load(fresh / "fields" / fn), np.load(pf)
        same_keys = set(za.files) == set(zb.files)
        identical = same_keys and all(za[k].shape == zb[k].shape and np.array_equal(za[k], zb[k]) for k in za.files)
        mx = 0.0 if identical else max((float(np.max(np.abs(za[k] - zb[k]))) for k in za.files
                                          if za[k].shape == zb[k].shape and za[k].dtype.kind == "f" and za[k].size), default=float("nan"))
        nz[fn] = "bit-identical arrays" if identical else f"DIFFERENT (max abs diff {mx:.3e})"
        print(f"  {fn:<62} {nz[fn]}")
    summary["fresh_vs_prev_npz"] = nz

hdr("VALIDATION ISSUES")
for i in issues:
    print("  -", i)
print(f"  total issues: {len(issues)}")
summary["issues"] = issues
if json_out:
    json_out.write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
    print("summary JSON written to", json_out)
