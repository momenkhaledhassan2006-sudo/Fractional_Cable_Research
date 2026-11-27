"""Module 9: Config-driven numerical experiment suite, diagnostics, and convergence studies.

Implements:
- ``build_spatial_operator_from_spec``: constructs rectangular or reconstructed
  2D/3D FBM ``SpatialOperator`` instances from JSON domain specifications.
- ``run_single_experiment``: executes one experiment sweep (``N=M``, diagnostic
  variant, temporal-only convergence, or spatial-only convergence), computes
  all four error metrics, recalculates convergence orders, evaluates continuous
  manufactured-solution residuals across forcing conventions, and optionally
  exports raw field snapshots to ``.npz``.
- ``run_paper_manifest``: executes the 30-row paper manifest (Tables 3-14) and
  required diagnostic suite, writing ``paper_tables_summary.{csv,json}``,
  ``table_03.csv``..``table_14.csv``, ``diagnostics_summary.{csv,json}``, and
  ``fields/*.npz``.
- ``run_convergence_studies``: executes separate temporal-only and spatial-only
  convergence studies with documented fixed complementary resolutions, writing
  ``convergence_temporal.csv``, ``convergence_spatial.csv``, and
  ``convergence_studies.json``.
- ``run_experiment_suite``: end-to-end orchestrator writing timestamped logs and
  returning all computed experiment records.
"""

from __future__ import annotations

from collections.abc import Sequence
import csv
from datetime import datetime, timezone
import json
import logging
import math
from pathlib import Path
import platform
import time
from typing import Any, cast

import numpy as np
import scipy

from .fbm_2d import build_fbm_2d_multiblock, get_domain_2d_presets
from .fbm_3d import build_fbm_3d_multiblock, get_domain_3d_presets
from .manufactured import eval_continuous_residual, get_problem_spec
from .metrics import compute_convergence_orders, compute_error_metrics
from .rectangular import build_rectangular_operator
from .solver import solve_fractional_cable
from .types import (
    CouplingMode,
    ForcingConvention,
    SolverConfig,
    SpatialOperator,
    Step1Scheme,
)

RECORD_FIELDNAMES: tuple[str, ...] = (
    "record_kind",
    "experiment_id",
    "variant_id",
    "table_ref",
    "figure_ref",
    "test_id",
    "dimension",
    "domain_id",
    "domain_variant",
    "geometry_status",
    "is_reconstructed",
    "coupling_mode",
    "reproducibility_status",
    "alpha",
    "beta",
    "t_final",
    "degree_M",
    "n_nodes_per_axis",
    "n_steps",
    "tau",
    "n_dof",
    "forcing_convention",
    "step1_scheme",
    "newton_tol",
    "newton_max_iter",
    "newton_norm",
    "use_sparse",
    "rms",
    "co_rms",
    "l2_lgl",
    "co_l2_lgl",
    "l2_area_normalized",
    "co_l2_area_normalized",
    "linf",
    "domain_measure",
    "cpu_seconds",
    "benchmark_l2_error",
    "benchmark_co",
    "rel_diff_rms_vs_benchmark",
    "rel_diff_l2_vs_benchmark",
    "newton_iters_min",
    "newton_iters_max",
    "newton_iters_total",
    "max_newton_corr",
    "solver_status",
    "continuous_residual_lhs_linf",
    "continuous_residual_rhs_printed_linf",
    "continuous_residual_rhs_consistent_linf",
    "field_npz_path",
)


def _parse_bound_value(val: Any) -> float:
    if isinstance(val, (int, float)):
        return float(val)
    if isinstance(val, str):
        token = val.strip().lower()
        if token == "pi":
            return math.pi
        if token == "-pi":
            return -math.pi
        if token == "2*pi":
            return 2.0 * math.pi
        return float(token)
    raise ValueError(f"Unsupported bound coordinate value: {val!r}")


def build_spatial_operator_from_spec(
    domain_spec: dict[str, Any],
    degree: int,
    n_nodes_per_axis: int | None = None,
    coupling_mode: CouplingMode = "c0_value_and_normal_flux",
    use_sparse: bool = False,
) -> SpatialOperator:
    """Construct a 2D or 3D rectangular or reconstructed FBM ``SpatialOperator``."""
    kind = domain_spec.get("kind")
    if kind == "rectangular":
        raw_bounds = domain_spec["bounds"]
        bounds = [
            (_parse_bound_value(pair[0]), _parse_bound_value(pair[1]))
            for pair in raw_bounds
        ]
        return build_rectangular_operator(
            bounds=bounds,
            degree=degree,
            n_nodes_per_axis=n_nodes_per_axis,
            use_sparse=use_sparse,
        )

    if kind == "fbm_2d":
        domain_id = str(domain_spec["domain_id"])
        variant = str(domain_spec.get("variant", "default_reconstructed"))
        preset = get_domain_2d_presets(domain_id, variant=variant)
        n_nodes_eff = degree + 1 if n_nodes_per_axis is None else int(n_nodes_per_axis)
        return build_fbm_2d_multiblock(
            preset["blocks_seeds"],
            degree=degree,
            n_nodes=n_nodes_per_axis,
            coupling_mode=coupling_mode,
            use_sparse=use_sparse,
            name=f"{domain_id}_{variant}_M{degree}_n{n_nodes_eff}",
            provenance_note=str(preset["provenance_note"]),
        )

    if kind == "fbm_3d":
        domain_id = str(domain_spec["domain_id"])
        preset = get_domain_3d_presets(domain_id)
        n_nodes_eff = degree + 1 if n_nodes_per_axis is None else int(n_nodes_per_axis)
        return build_fbm_3d_multiblock(
            preset["blocks_seeds"],
            degree=degree,
            n_nodes=n_nodes_per_axis,
            coupling_mode=coupling_mode,
            use_sparse=use_sparse,
            name=f"{domain_id}_M{degree}_n{n_nodes_eff}",
            provenance_note=str(preset["provenance_note"]),
        )

    raise ValueError(
        f"Unknown domain_spec['kind']={kind!r}; expected 'rectangular', 'fbm_2d', or 'fbm_3d'"
    )


def _safe_convergence_orders(
    errors: Sequence[float | None],
    resolutions: Sequence[int],
) -> list[float | None]:
    """Compute convergence orders cleanly even when diagnostic entries are NaN/None."""
    n = len(errors)
    if n == 0:
        return []
    if all(
        err is not None and np.isfinite(float(err)) and float(err) > 0.0
        for err in errors
    ):
        clean_errs = [float(err) for err in errors if err is not None]
        # Only call compute_convergence_orders if consecutive resolutions differ
        if all(resolutions[i] != resolutions[i - 1] for i in range(1, n)):
            return compute_convergence_orders(clean_errs, resolutions)

    out: list[float | None] = [None]
    for idx in range(1, n):
        e_prev = errors[idx - 1]
        e_curr = errors[idx]
        r_prev = resolutions[idx - 1]
        r_curr = resolutions[idx]
        if (
            e_prev is None
            or e_curr is None
            or not (np.isfinite(float(e_prev)) and np.isfinite(float(e_curr)))
            or float(e_prev) <= 0.0
            or float(e_curr) <= 0.0
            or r_prev == r_curr
            or r_prev <= 0
            or r_curr <= 0
        ):
            out.append(None)
        else:
            out.append(
                float(
                    math.log(float(e_prev) / float(e_curr))
                    / math.log(float(r_curr) / float(r_prev))
                )
            )
    return out


def _resolve_sweep_points(entry: dict[str, Any]) -> list[tuple[int, int, int]]:
    """Return list of ``(degree_M, n_nodes_per_axis, n_steps)`` tuples for an entry."""
    if "runs" in entry:
        pts: list[tuple[int, int, int]] = []
        for item in entry["runs"]:
            deg = int(item["degree_M"])
            n_nodes = int(item.get("n_nodes_per_axis", deg + 1))
            n_steps = int(item["n_steps"])
            pts.append((deg, n_nodes, n_steps))
        return pts

    m_vals = [int(m) for m in entry["M_values"]]
    n_vals = [int(n) for n in entry["N_values"]]
    if len(m_vals) != len(n_vals):
        raise ValueError(
            f"M_values (len={len(m_vals)}) and N_values (len={len(n_vals)}) must match "
            f"for experiment {entry.get('experiment_id')!r}"
        )

    if "n_nodes_per_axis_values" in entry:
        node_vals = [int(v) for v in entry["n_nodes_per_axis_values"]]
        if len(node_vals) != len(m_vals):
            raise ValueError("n_nodes_per_axis_values length must match M_values")
    else:
        node_mode = str(entry.get("n_nodes_per_axis_mode", "M+1"))
        if node_mode == "M+1":
            node_vals = [m + 1 for m in m_vals]
        elif node_mode == "M":
            node_vals = list(m_vals)
        else:
            raise ValueError(f"Unknown n_nodes_per_axis_mode {node_mode!r}")

    return list(zip(m_vals, node_vals, n_vals, strict=True))


def _resolve_field_key(
    entry: dict[str, Any],
    degree: int,
    n_nodes: int,
    n_steps: int,
) -> str:
    field_keys = entry.get("field_keys", {})
    if str(degree) in field_keys:
        return str(field_keys[str(degree)])
    prefix = entry.get("field_key_prefix")
    if prefix:
        return f"{prefix}_M{degree}"
    exp_id = str(entry["experiment_id"])
    variant_id = str(entry.get("variant_id", "primary"))
    if variant_id == "primary":
        return f"{exp_id}_M{degree}"
    return f"{exp_id}_{variant_id}_M{degree}_N{n_steps}_n{n_nodes}"


def run_single_experiment(
    entry: dict[str, Any],
    *,
    fields_dir: Path | None = None,
    save_fields_for_degrees: Sequence[int] = (),
) -> list[dict[str, Any]]:
    """Run one configured experiment sweep and return structured result records."""
    record_kind = str(entry.get("record_kind", "paper_primary"))
    experiment_id = str(entry["experiment_id"])
    variant_id = str(entry.get("variant_id", "primary"))
    table_ref = str(entry.get("table_ref", "None"))
    figure_ref = str(entry.get("figure_ref", "None"))
    test_id = str(entry["test_id"])
    alpha = float(entry["alpha"])
    beta = float(entry["beta"])
    domain_spec = dict(entry["domain"])
    coupling_mode = cast(
        CouplingMode, entry.get("coupling_mode", "c0_value_and_normal_flux")
    )
    reproducibility_status = str(
        entry.get("reproducibility_status", "unspecified")
    )

    forcing_convention = cast(
        ForcingConvention, entry.get("forcing_convention", "lhs_phi")
    )
    step1_scheme = cast(
        Step1Scheme, entry.get("step1_scheme", "linear_full_weight")
    )
    newton_tol = float(entry.get("newton_tol", 1e-12))
    newton_max_iter = int(entry.get("newton_max_iter", 10))
    newton_norm = str(entry.get("newton_norm", "inf_abs"))
    if newton_norm not in ("inf_abs", "inf_rel"):
        raise ValueError(f"Unknown newton_norm {newton_norm!r}")

    problem = get_problem_spec(test_id, alpha, beta)
    default_sparse = problem.dim == 3
    use_sparse = bool(entry.get("use_sparse", default_sparse))

    cfg = SolverConfig(
        forcing_convention=forcing_convention,
        step1_scheme=step1_scheme,
        newton_tol=newton_tol,
        newton_max_iter=newton_max_iter,
        newton_norm=cast(Any, newton_norm),
        use_sparse=use_sparse,
    )

    sweep_pts = _resolve_sweep_points(entry)
    bench_errors = entry.get("benchmark_l2_errors")
    bench_cos = entry.get("benchmark_co_values")

    save_degrees = {int(d) for d in save_fields_for_degrees} | {
        int(d) for d in entry.get("save_fields_for_degrees", ())
    }

    domain_id = str(
        domain_spec.get("domain_id", domain_spec.get("name", domain_spec["kind"]))
    )
    domain_variant = str(domain_spec.get("variant", "standard"))

    records: list[dict[str, Any]] = []
    rms_list: list[float | None] = []
    l2_list: list[float | None] = []
    l2_norm_list: list[float | None] = []
    co_resolutions: list[int] = []

    is_temporal_sweep = record_kind == "temporal_convergence" or (
        len(sweep_pts) > 1
        and len({pt[0] for pt in sweep_pts}) == 1
        and len({pt[2] for pt in sweep_pts}) > 1
    )

    for idx, (deg_m, n_nodes, n_steps) in enumerate(sweep_pts):
        spatial = build_spatial_operator_from_spec(
            domain_spec,
            degree=deg_m,
            n_nodes_per_axis=n_nodes,
            coupling_mode=coupling_mode,
            use_sparse=use_sparse,
        )
        n_dof = int(spatial.coords.shape[0])

        res_lhs_linf = float(
            np.max(
                np.abs(
                    eval_continuous_residual(
                        problem, spatial.coords, problem.t_final, "lhs_phi"
                    )
                )
            )
        )
        res_rhs_pr_linf = float(
            np.max(
                np.abs(
                    eval_continuous_residual(
                        problem, spatial.coords, problem.t_final, "rhs_phi_printed"
                    )
                )
            )
        )
        res_rhs_cons_linf = float(
            np.max(
                np.abs(
                    eval_continuous_residual(
                        problem, spatial.coords, problem.t_final, "rhs_phi_consistent"
                    )
                )
            )
        )

        v_exact = problem.exact_fn(spatial.coords, problem.t_final)

        t_wall0 = time.perf_counter()
        solver_status = "converged"
        field_npz_path = ""
        try:
            with np.errstate(over="raise", invalid="raise", divide="raise"):
                solve_res = solve_fractional_cable(
                    problem, spatial, n_steps=n_steps, config=cfg
                )
            cpu_sec = float(solve_res.cpu_seconds)
            tau_val = float(solve_res.tau)
            iters = solve_res.newton_iters_per_step
            iters_min = int(min(iters)) if iters else 0
            iters_max = int(max(iters)) if iters else 0
            iters_total = int(sum(iters))
            max_corr = float(solve_res.max_newton_corr)

            if not (
                np.all(np.isfinite(solve_res.v_final)) and np.isfinite(max_corr)
            ):
                solver_status = "diverged_nonfinite"
                rms_val: float | None = float("nan")
                l2_val: float | None = float("nan") if spatial.jacobian_det is not None else None
                l2_area_val: float | None = (
                    float("nan") if spatial.jacobian_det is not None else None
                )
                linf_val: float | None = float("nan")
                dom_measure: float | None = None
            else:
                metrics = compute_error_metrics(v_exact, solve_res.v_final, spatial)
                rms_val = metrics.rms
                l2_val = metrics.l2_lgl
                l2_area_val = metrics.l2_area_normalized
                linf_val = metrics.linf
                dom_measure = metrics.domain_measure

                if (
                    not problem.is_linear
                    and iters_max >= newton_max_iter
                    and max_corr >= newton_tol
                ):
                    solver_status = "max_iter_reached"

                if fields_dir is not None and deg_m in save_degrees:
                    fields_dir.mkdir(parents=True, exist_ok=True)
                    field_key = _resolve_field_key(entry, deg_m, n_nodes, n_steps)
                    npz_file = fields_dir / f"{field_key}.npz"
                    j_det_arr = (
                        np.asarray(spatial.jacobian_det, dtype=np.float64)
                        if spatial.jacobian_det is not None
                        else np.empty(0, dtype=np.float64)
                    )
                    np.savez_compressed(
                        npz_file,
                        coords=spatial.coords,
                        v_num=solve_res.v_final,
                        v_exact=v_exact,
                        abs_error=np.abs(v_exact - solve_res.v_final),
                        boundary_mask=spatial.boundary_mask,
                        block_ids=spatial.block_ids,
                        block_shapes=np.asarray(spatial.block_shapes, dtype=np.int64),
                        jacobian_det=j_det_arr,
                        dim=np.int64(spatial.dim),
                        degree=np.int64(spatial.degree),
                        n_nodes_per_axis=np.int64(spatial.n_nodes_per_axis),
                        n_steps=np.int64(n_steps),
                        alpha=np.float64(alpha),
                        beta=np.float64(beta),
                        t_final=np.float64(problem.t_final),
                    )
                    field_npz_path = str(npz_file)
        except (FloatingPointError, np.linalg.LinAlgError, RuntimeError, ValueError):
            cpu_sec = float(time.perf_counter() - t_wall0)
            tau_val = float(problem.t_final) / float(n_steps)
            iters_min = 0
            iters_max = newton_max_iter
            iters_total = 0
            max_corr = float("nan")
            solver_status = "diverged_nonfinite"
            rms_val = float("nan")
            l2_val = float("nan") if spatial.jacobian_det is not None else None
            l2_area_val = float("nan") if spatial.jacobian_det is not None else None
            linf_val = float("nan")
            dom_measure = None

        b_err: float | None = None
        if bench_errors is not None and idx < len(bench_errors) and bench_errors[idx] is not None:
            b_err = float(bench_errors[idx])
        b_co: float | None = None
        if bench_cos is not None and idx < len(bench_cos) and bench_cos[idx] is not None:
            b_co = float(bench_cos[idx])

        rel_diff_rms: float | None = None
        if b_err is not None and b_err != 0.0 and rms_val is not None and np.isfinite(rms_val):
            rel_diff_rms = abs(rms_val - b_err) / abs(b_err)

        rel_diff_l2: float | None = None
        if b_err is not None and b_err != 0.0 and l2_val is not None and np.isfinite(l2_val):
            rel_diff_l2 = abs(l2_val - b_err) / abs(b_err)

        rms_list.append(rms_val)
        l2_list.append(l2_val)
        l2_norm_list.append(l2_area_val)
        co_resolutions.append(n_steps if is_temporal_sweep else deg_m)

        records.append(
            {
                "record_kind": record_kind,
                "experiment_id": experiment_id,
                "variant_id": variant_id,
                "table_ref": table_ref,
                "figure_ref": figure_ref,
                "test_id": test_id,
                "dimension": int(spatial.dim),
                "domain_id": domain_id,
                "domain_variant": domain_variant,
                "geometry_status": spatial.geometry_status,
                "is_reconstructed": bool(spatial.is_reconstructed),
                "coupling_mode": coupling_mode,
                "reproducibility_status": reproducibility_status,
                "alpha": alpha,
                "beta": beta,
                "t_final": float(problem.t_final),
                "degree_M": deg_m,
                "n_nodes_per_axis": n_nodes,
                "n_steps": n_steps,
                "tau": tau_val,
                "n_dof": n_dof,
                "forcing_convention": forcing_convention,
                "step1_scheme": step1_scheme,
                "newton_tol": newton_tol,
                "newton_max_iter": newton_max_iter,
                "newton_norm": newton_norm,
                "use_sparse": use_sparse,
                "rms": rms_val,
                "co_rms": None,
                "l2_lgl": l2_val,
                "co_l2_lgl": None,
                "l2_area_normalized": l2_area_val,
                "co_l2_area_normalized": None,
                "linf": linf_val,
                "domain_measure": dom_measure,
                "cpu_seconds": cpu_sec,
                "benchmark_l2_error": b_err,
                "benchmark_co": b_co,
                "rel_diff_rms_vs_benchmark": rel_diff_rms,
                "rel_diff_l2_vs_benchmark": rel_diff_l2,
                "newton_iters_min": iters_min,
                "newton_iters_max": iters_max,
                "newton_iters_total": iters_total,
                "max_newton_corr": max_corr,
                "solver_status": solver_status,
                "continuous_residual_lhs_linf": res_lhs_linf,
                "continuous_residual_rhs_printed_linf": res_rhs_pr_linf,
                "continuous_residual_rhs_consistent_linf": res_rhs_cons_linf,
                "field_npz_path": field_npz_path,
            }
        )

    co_rms = _safe_convergence_orders(rms_list, co_resolutions)
    co_l2 = _safe_convergence_orders(l2_list, co_resolutions)
    co_l2_norm = _safe_convergence_orders(l2_norm_list, co_resolutions)

    for idx, rec in enumerate(records):
        rec["co_rms"] = co_rms[idx]
        rec["co_l2_lgl"] = co_l2[idx]
        rec["co_l2_area_normalized"] = co_l2_norm[idx]

    return records


def _format_csv_cell(val: Any) -> str:
    if val is None:
        return ""
    if isinstance(val, bool):
        return "True" if val else "False"
    if isinstance(val, (float, np.floating)):
        if np.isnan(val):
            return "nan"
        if np.isinf(val):
            return "inf" if val > 0 else "-inf"
        return f"{float(val):.12g}"
    return str(val)


def _write_records_csv(path: Path, records: Sequence[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(RECORD_FIELDNAMES))
        writer.writeheader()
        for rec in records:
            row = {k: _format_csv_cell(rec.get(k)) for k in RECORD_FIELDNAMES}
            writer.writerow(row)


def _json_sanitize(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _json_sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_sanitize(v) for v in obj]
    if isinstance(obj, np.integer):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        fval = float(obj)
        return None if not np.isfinite(fval) else fval
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def _write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(_json_sanitize(payload), handle, indent=2)


def _table_filename(table_ref: str) -> str:
    # e.g. "Table 3" -> "table_03.csv", "Table 14" -> "table_14.csv"
    parts = table_ref.strip().split()
    if len(parts) == 2 and parts[0].lower() == "table" and parts[1].isdigit():
        return f"table_{int(parts[1]):02d}.csv"
    safe = table_ref.strip().lower().replace(" ", "_")
    return f"{safe}.csv"


def run_paper_manifest(
    config_path: Path,
    output_dir: Path,
    *,
    only_ids: Sequence[str] | None = None,
    include_diagnostics: bool = True,
    logger: logging.Logger | None = None,
) -> dict[str, Any]:
    """Execute configured paper manifest rows and diagnostics, writing CSV/JSON/npz."""
    cfg_data = json.loads(Path(config_path).read_text(encoding="utf-8"))
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    fields_dir = out_dir / "fields"

    only_set = set(only_ids) if only_ids else None

    primary_entries = list(cfg_data.get("paper_experiments", []))
    diag_entries = list(cfg_data.get("diagnostics", [])) if include_diagnostics else []

    primary_rows: list[dict[str, Any]] = []
    for entry in primary_entries:
        exp_id = str(entry["experiment_id"])
        if only_set is not None and exp_id not in only_set:
            continue
        if logger is not None:
            logger.info(
                "Running paper_primary %s (%s, alpha=%s, beta=%s, domain=%s)",
                exp_id,
                entry.get("table_ref", "None"),
                entry["alpha"],
                entry["beta"],
                entry["domain"].get("domain_id", entry["domain"].get("kind")),
            )
        rows = run_single_experiment(entry, fields_dir=fields_dir)
        primary_rows.extend(rows)
        if logger is not None:
            for r in rows:
                logger.info(
                    "  [primary] %s M=%d N=%d status=%s rms=%.4e l2=%.4e co_rms=%s cpu=%.3fs",
                    exp_id,
                    r["degree_M"],
                    r["n_steps"],
                    r["solver_status"],
                    r["rms"] if r["rms"] is not None else float("nan"),
                    r["l2_lgl"] if r["l2_lgl"] is not None else float("nan"),
                    f"{r['co_rms']:.4f}" if r["co_rms"] is not None else "-",
                    r["cpu_seconds"],
                )

    diag_rows: list[dict[str, Any]] = []
    for entry in diag_entries:
        exp_id = str(entry["experiment_id"])
        var_id = str(entry.get("variant_id", "diagnostic"))
        if only_set is not None and exp_id not in only_set and var_id not in only_set:
            continue
        if logger is not None:
            logger.info("Running diagnostic %s [%s]", exp_id, var_id)
        rows = run_single_experiment(entry, fields_dir=fields_dir)
        diag_rows.extend(rows)
        if logger is not None:
            for r in rows:
                logger.info(
                    "  [diag] %s/%s M=%d N=%d status=%s rms=%.4e res_rhs_pr=%.3e cpu=%.3fs",
                    exp_id,
                    var_id,
                    r["degree_M"],
                    r["n_steps"],
                    r["solver_status"],
                    r["rms"] if r["rms"] is not None else float("nan"),
                    r["continuous_residual_rhs_printed_linf"],
                    r["cpu_seconds"],
                )

    if primary_rows or only_set is None:
        _write_records_csv(out_dir / "paper_tables_summary.csv", primary_rows)
        tables_grouped: dict[str, list[dict[str, Any]]] = {}
        for r in primary_rows:
            tref = str(r["table_ref"])
            tables_grouped.setdefault(tref, []).append(r)
        for tref, trows in sorted(tables_grouped.items()):
            _write_records_csv(out_dir / _table_filename(tref), trows)
        _write_json(
            out_dir / "paper_tables_summary.json",
            {
                "generated_utc": datetime.now(timezone.utc).isoformat(),
                "config_path": str(config_path),
                "n_rows": len(primary_rows),
                "feasibility_notes": cfg_data.get("feasibility_notes", []),
                "rows": primary_rows,
            },
        )

    if include_diagnostics and (diag_rows or only_set is None):
        _write_records_csv(out_dir / "diagnostics_summary.csv", diag_rows)
        _write_json(
            out_dir / "diagnostics_summary.json",
            {
                "generated_utc": datetime.now(timezone.utc).isoformat(),
                "config_path": str(config_path),
                "n_rows": len(diag_rows),
                "rows": diag_rows,
            },
        )

    return {
        "paper_primary": primary_rows,
        "diagnostics": diag_rows,
    }


def run_convergence_studies(
    config_path: Path,
    output_dir: Path,
    *,
    only_ids: Sequence[str] | None = None,
    logger: logging.Logger | None = None,
) -> dict[str, list[dict[str, Any]]]:
    """Run separate temporal-only and spatial-only convergence studies."""
    cfg_data = json.loads(Path(config_path).read_text(encoding="utf-8"))
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    fields_dir = out_dir / "fields"

    only_set = set(only_ids) if only_ids else None
    studies = list(cfg_data.get("studies", []))

    temporal_rows: list[dict[str, Any]] = []
    spatial_rows: list[dict[str, Any]] = []
    study_meta: list[dict[str, Any]] = []

    for study in studies:
        study_id = str(study["experiment_id"])
        if only_set is not None and study_id not in only_set:
            continue
        mode = str(study["study_mode"])
        if mode not in ("temporal", "spatial"):
            raise ValueError(f"Unknown study_mode {mode!r} in {study_id!r}")

        entry = dict(study)
        entry["record_kind"] = (
            "temporal_convergence" if mode == "temporal" else "spatial_convergence"
        )
        entry.setdefault("variant_id", study_id)
        entry.setdefault("table_ref", "Convergence")
        entry.setdefault("figure_ref", "None")
        entry.setdefault("reproducibility_status", "convergence_study")

        if logger is not None:
            logger.info(
                "Running %s convergence study %s (%s): %s",
                mode,
                study_id,
                study["test_id"],
                study.get("justification", ""),
            )

        rows = run_single_experiment(entry, fields_dir=fields_dir)
        if mode == "temporal":
            temporal_rows.extend(rows)
        else:
            spatial_rows.extend(rows)

        study_meta.append(
            {
                "experiment_id": study_id,
                "study_mode": mode,
                "test_id": study["test_id"],
                "domain": study["domain"],
                "alpha": study["alpha"],
                "beta": study["beta"],
                "fixed_parameter": study.get("fixed_parameter", ""),
                "justification": study.get("justification", ""),
                "n_rows": len(rows),
            }
        )

        if logger is not None:
            for r in rows:
                logger.info(
                    "  [%s] %s M=%d N=%d rms=%.4e co_rms=%s l2=%.4e cpu=%.3fs",
                    mode,
                    study_id,
                    r["degree_M"],
                    r["n_steps"],
                    r["rms"] if r["rms"] is not None else float("nan"),
                    f"{r['co_rms']:.4f}" if r["co_rms"] is not None else "-",
                    r["l2_lgl"] if r["l2_lgl"] is not None else float("nan"),
                    r["cpu_seconds"],
                )

    if temporal_rows or only_set is None:
        _write_records_csv(out_dir / "convergence_temporal.csv", temporal_rows)
    if spatial_rows or only_set is None:
        _write_records_csv(out_dir / "convergence_spatial.csv", spatial_rows)

    _write_json(
        out_dir / "convergence_studies.json",
        {
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "config_path": str(config_path),
            "studies": study_meta,
            "temporal_rows": temporal_rows,
            "spatial_rows": spatial_rows,
        },
    )

    return {
        "temporal": temporal_rows,
        "spatial": spatial_rows,
    }


def _configure_suite_logger(log_path: Path) -> tuple[logging.Logger, logging.Handler]:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger(f"fractional_cable.experiments.{id(log_path)}")
    logger.setLevel(logging.INFO)
    logger.propagate = False
    handler = logging.FileHandler(log_path, mode="w", encoding="utf-8")
    handler.setFormatter(
        logging.Formatter("%(asctime)sZ | %(levelname)s | %(message)s")
    )
    handler.formatter.converter = time.gmtime  # type: ignore[union-attr]
    logger.addHandler(handler)
    return logger, handler


def run_experiment_suite(
    config_path: Path,
    output_dir: Path,
    log_path: Path,
    *,
    convergence_config_path: Path | None = None,
) -> list[dict[str, Any]]:
    """Run full paper manifest, diagnostics, and convergence suite with logging."""
    cfg_path = Path(config_path)
    out_dir = Path(output_dir)
    lg_path = Path(log_path)
    conv_path = (
        Path(convergence_config_path)
        if convergence_config_path is not None
        else (cfg_path.parent / "convergence_studies.json")
    )

    logger, handler = _configure_suite_logger(lg_path)
    try:
        logger.info("Starting run_experiment_suite")
        logger.info(
            "Environment: python=%s numpy=%s scipy=%s platform=%s",
            platform.python_version(),
            np.__version__,
            scipy.__version__,
            platform.platform(),
        )
        manifest_res = run_paper_manifest(cfg_path, out_dir, logger=logger)
        all_rows: list[dict[str, Any]] = []
        all_rows.extend(manifest_res["paper_primary"])
        all_rows.extend(manifest_res["diagnostics"])

        if conv_path.is_file():
            conv_res = run_convergence_studies(conv_path, out_dir, logger=logger)
            all_rows.extend(conv_res["temporal"])
            all_rows.extend(conv_res["spatial"])

        logger.info("Finished run_experiment_suite (%d total records)", len(all_rows))
        return all_rows
    finally:
        logger.removeHandler(handler)
        handler.close()


__all__ = [
    "RECORD_FIELDNAMES",
    "build_spatial_operator_from_spec",
    "run_convergence_studies",
    "run_experiment_suite",
    "run_paper_manifest",
    "run_single_experiment",
]
