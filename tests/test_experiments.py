"""Unit, parity, config, and integration tests for Module 9 and solver optimization."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
import pytest

import fractional_cable as fc
from fractional_cable import (
    RECORD_FIELDNAMES,
    SolverConfig,
    apply_dirichlet_and_interface_rows,
    bdf2_history_rhs,
    build_bdf2_lhs_matrix,
    build_fbm_2d_multiblock,
    build_rectangular_operator,
    build_spatial_operator_from_spec,
    build_step1_system,
    get_domain_2d_presets,
    get_problem_spec,
    run_convergence_studies,
    run_experiment_suite,
    run_paper_manifest,
    run_single_experiment,
    solve_fractional_cable,
    wsgd_history_convolution,
    wsgd_weights,
)
from fractional_cable.manufactured import eval_forcing

REPO_ROOT = Path(__file__).resolve().parents[1]


def _reference_direct_lu_nonlinear_solve(
    problem: fc.ProblemSpec,
    spatial: fc.SpatialOperator,
    n_steps: int,
    config: SolverConfig,
) -> tuple[np.ndarray, list[int]]:
    """Reference step-by-step uncondensed direct np.linalg.solve Newton solver."""
    n_dof = spatial.coords.shape[0]
    tau = float(problem.t_final) / float(n_steps)
    lap = (
        spatial.laplacian.toarray()
        if hasattr(spatial.laplacian, "toarray")
        else np.asarray(spatial.laplacian, dtype=np.float64)
    )
    v0 = problem.initial_fn(spatial.coords)
    v_hist = [v0]
    lap_hist = [lap @ v0]
    w_a = wsgd_weights(1.0 - problem.alpha, n_steps)
    w_b = wsgd_weights(1.0 - problem.beta, n_steps)
    phi_sign = 1.0 if config.forcing_convention == "lhs_phi" else -1.0
    iters_list: list[int] = []

    f0 = eval_forcing(problem, spatial.coords, 0.0, config.forcing_convention)
    fh = eval_forcing(problem, spatial.coords, 0.5 * tau, config.forcing_convention)
    f1 = eval_forcing(problem, spatial.coords, tau, config.forcing_convention)
    a1, b1 = build_step1_system(
        scheme=config.step1_scheme,
        tau=tau,
        alpha=problem.alpha,
        beta=problem.beta,
        w0_alpha=float(w_a[0]),
        w1_alpha=float(w_a[1]),
        w0_beta=float(w_b[0]),
        w1_beta=float(w_b[1]),
        laplacian=lap,
        v0=v0,
        f0=f0,
        f_half=fh,
        f1=f1,
        phi_v0=problem.phi_fn(v0),
        phi_placement="lhs" if phi_sign > 0 else "rhs",
    )
    ex1 = problem.exact_fn(spatial.coords, tau)
    a1_bc, b1_bc = apply_dirichlet_and_interface_rows(a1, b1, spatial, ex1, ex1)
    v1 = np.linalg.solve(np.asarray(a1_bc, dtype=np.float64), b1_bc)
    v_hist.append(v1)
    lap_hist.append(lap @ v1)
    iters_list.append(0)

    a_bdf2 = np.asarray(
        build_bdf2_lhs_matrix(
            n_dof, tau, problem.alpha, problem.beta, float(w_a[0]), float(w_b[0]), lap
        ),
        dtype=np.float64,
    )
    diag_idx = np.diag_indices(n_dof)
    for n in range(2, n_steps + 1):
        t_n = n * tau
        ha = wsgd_history_convolution(w_a, lap_hist, n)
        hb = wsgd_history_convolution(w_b, v_hist, n)
        fn = eval_forcing(problem, spatial.coords, t_n, config.forcing_convention)
        bn = (
            bdf2_history_rhs(v_hist[n - 1], v_hist[n - 2])
            + (tau ** problem.alpha) * ha
            - (tau ** problem.beta) * hb
            + tau * fn
        )
        ex_n = problem.exact_fn(spatial.coords, t_n)
        v_curr = v_hist[n - 1].copy()
        v_curr[spatial.boundary_mask] = ex_n[spatial.boundary_mask]
        it_used = 0
        for it in range(1, config.newton_max_iter + 1):
            res = a_bdf2 @ v_curr + phi_sign * tau * problem.phi_fn(v_curr) - bn
            jac = a_bdf2.copy()
            jac[diag_idx] += phi_sign * tau * problem.phi_prime_fn(v_curr)
            jac_bc, rhs_bc = apply_dirichlet_and_interface_rows(
                jac, -res, spatial, ex_n, ex_n, v_current=v_curr
            )
            delta = np.linalg.solve(np.asarray(jac_bc, dtype=np.float64), rhs_bc)
            v_curr = v_curr + delta
            it_used = it
            if float(np.max(np.abs(delta))) < config.newton_tol:
                break
        iters_list.append(it_used)
        v_hist.append(v_curr)
        lap_hist.append(lap @ v_curr)

    return v_hist[-1], iters_list


@pytest.mark.parametrize("case", ["rect2d_gmres", "rect3d_gmres", "fbm2d_omega1_gmres"])
def test_solver_precondensed_gmres_newton_exact_parity_with_direct_lu(
    case: str,
) -> None:
    if case == "rect2d_gmres":
        # M=19 -> n_free = 18^2 = 324 > 300 (exercises GMRES path)
        problem = get_problem_spec("test2_2d", 0.3, 0.3)
        spatial_opt = build_rectangular_operator(
            [(0.0, math.pi), (0.0, math.pi)], degree=19, use_sparse=False
        )
        spatial_ref = spatial_opt
        n_steps = 4
        cfg = SolverConfig(use_sparse=False)
    elif case == "rect3d_gmres":
        # M=8 -> n_free = 7^3 = 343 > 300 (exercises 3D sparse->dense-free GMRES path)
        problem = get_problem_spec("test2_3d", 0.1, 0.3)
        spatial_opt = build_rectangular_operator(
            [(0.0, math.pi), (0.0, math.pi), (0.0, math.pi)], degree=8, use_sparse=True
        )
        spatial_ref = build_rectangular_operator(
            [(0.0, math.pi), (0.0, math.pi), (0.0, math.pi)], degree=8, use_sparse=False
        )
        n_steps = 4
        cfg = SolverConfig(use_sparse=True)
    else:
        # 4-block omega1 at M=10 -> n_dof = 484, n_free = 404 > 300 (multi-block + junction)
        problem = get_problem_spec("test3_2d", 0.4, 0.8)
        preset = get_domain_2d_presets("omega1", variant="default_reconstructed")
        spatial_opt = build_fbm_2d_multiblock(preset["blocks_seeds"], degree=10)
        spatial_ref = spatial_opt
        n_steps = 4
        cfg = SolverConfig(use_sparse=False)

    assert int(np.sum(~spatial_opt.boundary_mask)) > 300
    res_opt = solve_fractional_cable(problem, spatial_opt, n_steps=n_steps, config=cfg)
    v_ref, iters_ref = _reference_direct_lu_nonlinear_solve(
        problem, spatial_ref, n_steps=n_steps, config=cfg
    )

    np.testing.assert_allclose(res_opt.v_final, v_ref, atol=1e-11, rtol=1e-11)
    assert res_opt.newton_iters_per_step == iters_ref


def test_experiment_configs_completeness_and_schema() -> None:
    manifest_rows = list(
        csv.DictReader(
            (REPO_ROOT / "research" / "experiment_manifest.csv").open(
                "r", encoding="utf-8"
            )
        )
    )
    paper_cfg = json.loads(
        (REPO_ROOT / "configs" / "experiments_paper.json").read_text(encoding="utf-8")
    )
    conv_cfg = json.loads(
        (REPO_ROOT / "configs" / "convergence_studies.json").read_text(encoding="utf-8")
    )

    paper_exps = paper_cfg["paper_experiments"]
    assert len(paper_exps) == 30
    assert [e["experiment_id"] for e in paper_exps] == [
        r["experiment_id"] for r in manifest_rows
    ]
    tables = {e["table_ref"] for e in paper_exps}
    assert tables == {f"Table {k}" for k in range(3, 15)}

    for exp in paper_exps:
        tnum = int(exp["table_ref"].split()[1])
        if tnum in (3, 4, 7):
            assert exp["reproducibility_status"] == "calibrated_pass"
        else:
            assert exp["reproducibility_status"] == "blocked_unresolved"

    diags = paper_cfg["diagnostics"]
    assert len(diags) >= 40
    diag_variants = {d["variant_id"] for d in diags}
    assert "forcing_rhs_phi_printed" in diag_variants
    assert "forcing_rhs_phi_consistent" in diag_variants
    assert "step1_printed_half_weight_cn_midpoint" in diag_variants
    assert "nodes_M" in diag_variants
    assert "newton_N10_inf_rel" in diag_variants
    assert "topology_omega5_solid_stated" in diag_variants
    assert "topology_omega6_7block_cubed_sphere" in diag_variants

    studies = conv_cfg["studies"]
    modes = {s["study_mode"] for s in studies}
    assert modes == {"temporal", "spatial"}
    dims = {s["domain"]["kind"] for s in studies}
    assert dims == {"rectangular", "fbm_2d", "fbm_3d"}
    for s in studies:
        assert s["fixed_parameter"]
        assert s["justification"]


def test_run_single_experiment_2d_3d_fbm_and_continuous_residuals(tmp_path: Path) -> None:
    # 1. Fast 2D rect linear temporal sweep (CO ~ 2.0)
    entry_2d = {
        "record_kind": "temporal_convergence",
        "experiment_id": "unit_t_2d",
        "test_id": "test1_2d",
        "alpha": 0.5,
        "beta": 0.5,
        "domain": {
            "kind": "rectangular",
            "domain_id": "rect_2d_01",
            "bounds": [[0.0, 1.0], [0.0, 1.0]],
        },
        "M_values": [10, 10, 10],
        "N_values": [4, 8, 16],
        "use_sparse": False,
    }
    rows_2d = run_single_experiment(
        entry_2d, fields_dir=tmp_path / "fields", save_fields_for_degrees=(10,)
    )
    assert len(rows_2d) == 3
    assert rows_2d[0]["co_rms"] is None
    assert rows_2d[1]["co_rms"] == pytest.approx(2.08, abs=0.1)
    assert rows_2d[2]["co_rms"] == pytest.approx(2.04, abs=0.1)
    assert Path(rows_2d[-1]["field_npz_path"]).is_file()

    # 2. Fast 3D rect linear
    entry_3d = {
        "record_kind": "paper_primary",
        "experiment_id": "unit_3d_rect",
        "test_id": "test1_3d",
        "alpha": 0.5,
        "beta": 0.5,
        "domain": {
            "kind": "rectangular",
            "domain_id": "rect_3d_01",
            "bounds": [[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]],
        },
        "M_values": [4],
        "N_values": [4],
        "use_sparse": True,
    }
    rows_3d = run_single_experiment(entry_3d)
    assert rows_3d[0]["solver_status"] == "converged"
    assert rows_3d[0]["l2_lgl"] is not None and rows_3d[0]["l2_lgl"] > 0.0

    # 3. 2D FBM (omega3) with rhs_phi_printed verifying -2*Phi(v) continuous residual invariant
    entry_fbm2d = {
        "record_kind": "diagnostic",
        "experiment_id": "unit_fbm2d_rhs_printed",
        "variant_id": "forcing_rhs_phi_printed",
        "test_id": "test3_2d",
        "alpha": 0.5,
        "beta": 0.75,
        "domain": {
            "kind": "fbm_2d",
            "domain_id": "omega3",
            "variant": "default_reconstructed",
        },
        "M_values": [4],
        "N_values": [4],
        "forcing_convention": "rhs_phi_printed",
        "use_sparse": False,
    }
    rows_fbm2d = run_single_experiment(entry_fbm2d)
    r2 = rows_fbm2d[0]
    assert r2["is_reconstructed"] is True
    assert r2["geometry_status"] == "reconstructed_blocked"
    assert r2["continuous_residual_lhs_linf"] < 1e-13
    assert r2["continuous_residual_rhs_consistent_linf"] < 1e-13
    # At t=1 on omega3, max |v| = 1 -> max |-2*(v^2 - v)| = 2 * |0.25 - 0.5| = 0.5
    assert r2["continuous_residual_rhs_printed_linf"] == pytest.approx(0.5, rel=1e-3)

    # 4. 3D FBM (omega5_hollow_fig15_inferred)
    entry_fbm3d = {
        "record_kind": "paper_primary",
        "experiment_id": "unit_fbm3d",
        "test_id": "test4_3d",
        "alpha": 0.2,
        "beta": 0.8,
        "domain": {
            "kind": "fbm_3d",
            "domain_id": "omega5_hollow_fig15_inferred",
        },
        "M_values": [4],
        "N_values": [4],
        "use_sparse": True,
    }
    rows_fbm3d = run_single_experiment(
        entry_fbm3d, fields_dir=tmp_path / "fields", save_fields_for_degrees=(4,)
    )
    r3 = rows_fbm3d[0]
    assert r3["solver_status"] == "converged"
    assert r3["is_reconstructed"] is True
    npz_path = Path(r3["field_npz_path"])
    assert npz_path.is_file()
    with np.load(npz_path) as data:
        for key in (
            "coords",
            "v_num",
            "v_exact",
            "abs_error",
            "boundary_mask",
            "block_ids",
            "block_shapes",
            "jacobian_det",
            "dim",
            "degree",
        ):
            assert key in data
        assert data["block_shapes"].shape == (2, 3)


def test_run_experiment_suite_end_to_end_outputs(tmp_path: Path) -> None:
    paper_cfg = {
        "paper_experiments": [
            {
                "record_kind": "paper_primary",
                "experiment_id": "mini_t3",
                "table_ref": "Table 3",
                "test_id": "test1_2d",
                "alpha": 0.5,
                "beta": 0.5,
                "domain": {
                    "kind": "rectangular",
                    "domain_id": "rect_2d_01",
                    "bounds": [[0.0, 1.0], [0.0, 1.0]],
                },
                "M_values": [4, 8],
                "N_values": [4, 8],
                "benchmark_l2_errors": [3.5267e-3, 8.4949e-4],
                "benchmark_co_values": [None, 2.0536],
                "reproducibility_status": "calibrated_pass",
                "save_fields_for_degrees": [8],
            }
        ],
        "diagnostics": [
            {
                "record_kind": "diagnostic",
                "experiment_id": "mini_t3",
                "variant_id": "step1_cn_mid",
                "table_ref": "Table 3",
                "test_id": "test1_2d",
                "alpha": 0.5,
                "beta": 0.5,
                "domain": {
                    "kind": "rectangular",
                    "domain_id": "rect_2d_01",
                    "bounds": [[0.0, 1.0], [0.0, 1.0]],
                },
                "M_values": [4],
                "N_values": [4],
                "step1_scheme": "printed_half_weight_cn_midpoint",
                "reproducibility_status": "diagnostic",
            }
        ],
    }
    conv_cfg = {
        "studies": [
            {
                "experiment_id": "mini_conv_t",
                "study_mode": "temporal",
                "test_id": "test1_2d",
                "alpha": 0.5,
                "beta": 0.5,
                "domain": {
                    "kind": "rectangular",
                    "domain_id": "rect_2d_01",
                    "bounds": [[0.0, 1.0], [0.0, 1.0]],
                },
                "M_values": [8, 8],
                "N_values": [4, 8],
                "fixed_parameter": "M=8",
                "justification": "unit test",
            },
            {
                "experiment_id": "mini_conv_p",
                "study_mode": "spatial",
                "test_id": "test1_2d",
                "alpha": 0.5,
                "beta": 0.5,
                "domain": {
                    "kind": "rectangular",
                    "domain_id": "rect_2d_01",
                    "bounds": [[0.0, 1.0], [0.0, 1.0]],
                },
                "M_values": [2, 4],
                "N_values": [32, 32],
                "fixed_parameter": "N=32",
                "justification": "unit test",
            },
        ]
    }
    p_cfg_path = tmp_path / "paper.json"
    c_cfg_path = tmp_path / "conv.json"
    p_cfg_path.write_text(json.dumps(paper_cfg), encoding="utf-8")
    c_cfg_path.write_text(json.dumps(conv_cfg), encoding="utf-8")

    out_dir = tmp_path / "results"
    log_path = tmp_path / "logs" / "suite.log"
    all_rows = run_experiment_suite(
        p_cfg_path, out_dir, log_path, convergence_config_path=c_cfg_path
    )
    assert len(all_rows) == 7
    assert log_path.is_file()
    for fname in (
        "paper_tables_summary.csv",
        "paper_tables_summary.json",
        "table_03.csv",
        "diagnostics_summary.csv",
        "diagnostics_summary.json",
        "convergence_temporal.csv",
        "convergence_spatial.csv",
        "convergence_studies.json",
    ):
        assert (out_dir / fname).is_file(), f"Missing {fname}"

    with (out_dir / "table_03.csv").open("r", encoding="utf-8") as handle:
        t3_rows = list(csv.DictReader(handle))
    assert len(t3_rows) == 2
    assert tuple(t3_rows[0].keys()) == RECORD_FIELDNAMES
    assert float(t3_rows[0]["rel_diff_rms_vs_benchmark"]) < 1e-4

    # Verify __init__.py exports Module 9
    for sym in (
        "RECORD_FIELDNAMES",
        "build_spatial_operator_from_spec",
        "run_convergence_studies",
        "run_experiment_suite",
        "run_paper_manifest",
        "run_single_experiment",
    ):
        assert sym in fc.__all__
        assert hasattr(fc, sym)
