"""2D rectangular calibration and solver unit/integration tests for Module 8."""

from __future__ import annotations

import math

import numpy as np
import pytest
import scipy.sparse as sp

from fractional_cable import (
    InterfacePair,
    InterfaceSpec,
    SolverConfig,
    SpatialOperator,
    apply_dirichlet_and_interface_rows,
    build_rectangular_operator,
    compute_convergence_orders,
    compute_error_metrics,
    get_problem_spec,
    solve_fractional_cable,
)


def _assert_matches_4_sig_figs(actual: float, expected: float) -> None:
    """Verify 4-significant-digit agreement (matching printed paper tables)."""
    assert f"{actual:.4e}" == f"{expected:.4e}"
    assert actual == pytest.approx(expected, rel=1e-4, abs=0.0)


@pytest.mark.parametrize(
    ("alpha", "beta", "expected_rms", "expected_co"),
    [
        (
            0.1,
            0.1,
            [1.9966e-3, 4.8453e-4, 1.1542e-4, 2.7302e-5],
            [None, 2.0429, 2.0697, 2.0798],
        ),
        (
            0.5,
            0.5,
            [3.5267e-3, 8.4949e-4, 2.0709e-4, 5.0697e-5],
            [None, 2.0536, 2.0363, 2.0303],
        ),
        (
            0.9,
            0.9,
            [7.5133e-3, 1.9665e-3, 5.0525e-4, 1.2800e-4],
            [None, 1.9338, 1.9606, 1.9808],
        ),
    ],
)
def test_table3_test1_2d_equal_orders_calibration(
    alpha: float,
    beta: float,
    expected_rms: list[float],
    expected_co: list[float | None],
) -> None:
    resolutions = [4, 8, 16, 32]
    problem = get_problem_spec("test1_2d", alpha, beta)
    rms_errors: list[float] = []

    for m in resolutions:
        spatial = build_rectangular_operator([(0.0, 1.0), (0.0, 1.0)], degree=m)
        result = solve_fractional_cable(problem, spatial, n_steps=m)
        assert result.n_steps == m
        assert result.tau == pytest.approx(1.0 / m, rel=1e-14)
        assert result.cpu_seconds > 0.0
        assert result.newton_iters_per_step == [0] * m

        v_exact = problem.exact_fn(spatial.coords, problem.t_final)
        metrics = compute_error_metrics(v_exact, result.v_final, spatial)
        rms_errors.append(metrics.rms)

    orders = compute_convergence_orders(rms_errors, resolutions)
    for act, exp in zip(rms_errors, expected_rms, strict=True):
        _assert_matches_4_sig_figs(act, exp)

    assert orders[0] is None
    for act_co, exp_co in zip(orders[1:], expected_co[1:], strict=True):
        assert act_co is not None and exp_co is not None
        assert act_co == pytest.approx(exp_co, abs=1e-4)


@pytest.mark.parametrize(
    ("alpha", "beta", "expected_rms", "expected_co"),
    [
        (
            0.1,
            0.3,
            [1.1439e-3, 2.3856e-4, 4.7996e-5, 9.3358e-6],
            [None, 2.2616, 2.3134, 2.3621],
        ),
        (
            0.9,
            0.5,
            [7.7434e-3, 2.0020e-3, 5.1189e-4, 1.2935e-4],
            [None, 1.9515, 1.9676, 1.9846],
        ),
        (
            0.4,
            0.8,
            [1.4367e-3, 2.7828e-4, 5.7075e-5, 1.2300e-5],
            [None, 2.3682, 2.2856, 2.2142],
        ),
    ],
)
def test_table4_test1_2d_unequal_orders_calibration(
    alpha: float,
    beta: float,
    expected_rms: list[float],
    expected_co: list[float | None],
) -> None:
    resolutions = [4, 8, 16, 32]
    problem = get_problem_spec("test1_2d", alpha, beta)
    rms_errors: list[float] = []

    for m in resolutions:
        spatial = build_rectangular_operator([(0.0, 1.0), (0.0, 1.0)], degree=m)
        result = solve_fractional_cable(problem, spatial, n_steps=m)
        v_exact = problem.exact_fn(spatial.coords, problem.t_final)
        metrics = compute_error_metrics(v_exact, result.v_final, spatial)
        rms_errors.append(metrics.rms)

    orders = compute_convergence_orders(rms_errors, resolutions)
    for act, exp in zip(rms_errors, expected_rms, strict=True):
        _assert_matches_4_sig_figs(act, exp)

    assert orders[0] is None
    for act_co, exp_co in zip(orders[1:], expected_co[1:], strict=True):
        assert act_co is not None and exp_co is not None
        assert act_co == pytest.approx(exp_co, abs=1e-4)


@pytest.mark.parametrize(
    ("alpha", "beta", "expected_rms", "expected_co"),
    [
        (
            0.3,
            0.3,
            [3.6828e-3, 9.8295e-4, 4.4502e-4, 2.5272e-4],
            [None, 1.9056, 1.9544, 1.9669],
        ),
        (
            0.6,
            0.6,
            [2.0043e-3, 5.3869e-4, 2.4370e-4, 1.3831e-4],
            [None, 1.8956, 1.9562, 1.9690],
        ),
        (
            0.9,
            0.9,
            [8.8947e-4, 2.3928e-4, 1.0790e-4, 6.1133e-5],
            [None, 1.8943, 1.9641, 1.9750],
        ),
    ],
)
def test_table7_test2_2d_nonlinear_calibration(
    alpha: float,
    beta: float,
    expected_rms: list[float],
    expected_co: list[float | None],
) -> None:
    resolutions = [10, 20, 30, 40]
    problem = get_problem_spec("test2_2d", alpha, beta)
    config = SolverConfig(
        forcing_convention="lhs_phi",
        step1_scheme="linear_full_weight",
        newton_tol=1e-12,
        newton_max_iter=10,
        newton_norm="inf_abs",
    )
    rms_errors: list[float] = []

    for m in resolutions:
        spatial = build_rectangular_operator([(0.0, math.pi), (0.0, math.pi)], degree=m)
        result = solve_fractional_cable(problem, spatial, n_steps=m, config=config)
        assert result.tau == pytest.approx(2.0 / m, rel=1e-14)
        assert result.newton_iters_per_step[0] == 0
        assert all(1 <= it <= 10 for it in result.newton_iters_per_step[1:])
        assert result.max_newton_corr < 1e-12

        v_exact = problem.exact_fn(spatial.coords, problem.t_final)
        metrics = compute_error_metrics(v_exact, result.v_final, spatial)
        rms_errors.append(metrics.rms)

    orders = compute_convergence_orders(rms_errors, resolutions)
    for act, exp in zip(rms_errors, expected_rms, strict=True):
        _assert_matches_4_sig_figs(act, exp)

    assert orders[0] is None
    for act_co, exp_co in zip(orders[1:], expected_co[1:], strict=True):
        assert act_co is not None and exp_co is not None
        assert act_co == pytest.approx(exp_co, abs=1e-4)


def test_diagnostic_step1_and_rhs_phi_variants() -> None:
    # 1. Test 1 2D (M=4, alpha=beta=0.5): printed half-weight Step 1 vs calibrated default
    p1 = get_problem_spec("test1_2d", 0.5, 0.5)
    op4 = build_rectangular_operator([(0.0, 1.0), (0.0, 1.0)], degree=4)
    v_ex1 = p1.exact_fn(op4.coords, p1.t_final)

    res_cn_mid = solve_fractional_cable(
        p1, op4, n_steps=4, config=SolverConfig(step1_scheme="printed_half_weight_cn_midpoint")
    )
    rms_cn_mid = compute_error_metrics(v_ex1, res_cn_mid.v_final, op4).rms
    assert rms_cn_mid == pytest.approx(1.50769e-3, rel=1e-4)
    assert abs(rms_cn_mid - 3.5267e-3) > 1.5e-3

    res_cn_avg = solve_fractional_cable(
        p1, op4, n_steps=4, config=SolverConfig(step1_scheme="printed_half_weight_cn_avg")
    )
    rms_cn_avg = compute_error_metrics(v_ex1, res_cn_avg.v_final, op4).rms
    assert rms_cn_avg == pytest.approx(1.96293e-3, rel=1e-4)

    # 2. Test 2 2D (M=10, alpha=beta=0.3): RHS Phi printed & implicit Newton Step 1
    p2 = get_problem_spec("test2_2d", 0.3, 0.3)
    op10 = build_rectangular_operator([(0.0, math.pi), (0.0, math.pi)], degree=10)
    v_ex2 = p2.exact_fn(op10.coords, p2.t_final)

    res_rhs_printed = solve_fractional_cable(
        p2,
        op10,
        n_steps=10,
        config=SolverConfig(forcing_convention="rhs_phi_printed", newton_max_iter=10),
    )
    rms_rhs_printed = compute_error_metrics(v_ex2, res_rhs_printed.v_final, op10).rms
    assert rms_rhs_printed > 1.0
    assert any(it == 10 for it in res_rhs_printed.newton_iters_per_step)

    res_rhs_consistent = solve_fractional_cable(
        p2,
        op10,
        n_steps=10,
        config=SolverConfig(forcing_convention="rhs_phi_consistent", newton_max_iter=10),
    )
    rms_rhs_consistent = compute_error_metrics(v_ex2, res_rhs_consistent.v_final, op10).rms
    assert rms_rhs_consistent > 1e-2

    res_imp_step1 = solve_fractional_cable(
        p2,
        op10,
        n_steps=10,
        config=SolverConfig(step1_scheme="implicit_newton_full_weight"),
    )
    assert res_imp_step1.newton_iters_per_step[0] >= 1
    rms_imp_step1 = compute_error_metrics(v_ex2, res_imp_step1.v_final, op10).rms
    rel_diff = abs(rms_imp_step1 - 3.6828e-3) / 3.6828e-3
    assert 0.001 < rel_diff < 0.0025


@pytest.mark.parametrize(
    ("test_id", "bounds", "degree"),
    [
        ("test1_2d", [(0.0, 1.0), (0.0, 1.0)], 6),
        ("test2_2d", [(0.0, math.pi), (0.0, math.pi)], 6),
        ("test1_3d", [(0.0, 1.0), (0.0, 1.0), (0.0, 1.0)], 4),
        ("test2_3d", [(0.0, math.pi), (0.0, math.pi), (0.0, math.pi)], 4),
    ],
)
def test_dense_vs_sparse_solver_parity_2d_and_3d(
    test_id: str,
    bounds: list[tuple[float, float]],
    degree: int,
) -> None:
    problem = get_problem_spec(test_id, 0.4, 0.7)
    op_dense = build_rectangular_operator(bounds, degree=degree, use_sparse=False)
    op_sparse = build_rectangular_operator(bounds, degree=degree, use_sparse=True)

    res_dense = solve_fractional_cable(
        problem,
        op_dense,
        n_steps=degree,
        config=SolverConfig(use_sparse=False, newton_norm="inf_rel"),
        snapshot_steps=(0, 1, degree),
    )
    res_sparse = solve_fractional_cable(
        problem,
        op_sparse,
        n_steps=degree,
        config=SolverConfig(use_sparse=True, newton_norm="inf_rel"),
        snapshot_steps=(0, 1, degree),
    )

    np.testing.assert_allclose(res_sparse.v_final, res_dense.v_final, atol=1e-11, rtol=1e-11)
    assert res_sparse.newton_iters_per_step == res_dense.newton_iters_per_step
    assert set(res_dense.snapshots.keys()) == {0, 1, degree}
    for k in (0, 1, degree):
        np.testing.assert_allclose(
            res_sparse.snapshots[k], res_dense.snapshots[k], atol=1e-11, rtol=1e-11
        )


def _build_synthetic_2x2_multiblock_unit_square(
    degree: int, mode: str, use_sparse: bool = False
) -> SpatialOperator:
    """Build a 4-block 2x2 decomposition of [0, 1]^2 to test interface coupling & junctions."""
    boxes = [
        [(0.0, 0.5), (0.0, 0.5)],  # block 0: bottom-left
        [(0.5, 1.0), (0.0, 0.5)],  # block 1: bottom-right
        [(0.0, 0.5), (0.5, 1.0)],  # block 2: top-left
        [(0.5, 1.0), (0.5, 1.0)],  # block 3: top-right
    ]
    blocks = [build_rectangular_operator(b, degree=degree, use_sparse=use_sparse) for b in boxes]
    n_per = (degree + 1) ** 2
    coords = np.vstack([blk.coords for blk in blocks])
    n_dof = coords.shape[0]
    w_nd = np.concatenate([blk.lgl_weights_nd for blk in blocks])
    jac_det = np.concatenate([blk.jacobian_det for blk in blocks if blk.jacobian_det is not None])
    block_ids = np.concatenate(
        [np.full(n_per, b_idx, dtype=np.int64) for b_idx in range(4)]
    )

    # Exterior boundary: x=0, x=1, y=0, y=1 (excludes interior lines x=0.5, y=0.5)
    tol = 1e-12
    x = coords[:, 0]
    y = coords[:, 1]
    boundary_mask = (
        (np.abs(x - 0.0) < tol)
        | (np.abs(x - 1.0) < tol)
        | (np.abs(y - 0.0) < tol)
        | (np.abs(y - 1.0) < tol)
    )

    if use_sparse:
        laplacian = sp.block_diag([blk.laplacian for blk in blocks], format="csr")
        dx = sp.block_diag([blk.grad_mats[0] for blk in blocks], format="csr")
        dy = sp.block_diag([blk.grad_mats[1] for blk in blocks], format="csr")
        grad_mats = (dx, dy)
    else:
        laplacian = np.zeros((n_dof, n_dof), dtype=np.float64)
        dx = np.zeros((n_dof, n_dof), dtype=np.float64)
        dy = np.zeros((n_dof, n_dof), dtype=np.float64)
        for b_idx, blk in enumerate(blocks):
            s = slice(b_idx * n_per, (b_idx + 1) * n_per)
            laplacian[s, s] = blk.laplacian
            dx[s, s] = blk.grad_mats[0]
            dy[s, s] = blk.grad_mats[1]
        grad_mats = (dx, dy)

    def make_pair(b_a: int, b_b: int, normal_vec: tuple[float, float]) -> InterfacePair:
        ca = blocks[b_a].coords
        cb = blocks[b_b].coords
        idx_a: list[int] = []
        idx_b: list[int] = []
        junction: list[bool] = []
        for ia in range(n_per):
            dists = np.linalg.norm(cb - ca[ia], axis=1)
            ib = int(np.argmin(dists))
            if dists[ib] < 1e-11:
                idx_a.append(b_a * n_per + ia)
                idx_b.append(b_b * n_per + ib)
                is_j = bool(
                    abs(ca[ia, 0] - 0.5) < 1e-11 and abs(ca[ia, 1] - 0.5) < 1e-11
                )
                junction.append(is_j)
        normals = np.tile(np.array(normal_vec, dtype=np.float64), (len(idx_a), 1))
        return InterfacePair(
            node_a=np.asarray(idx_a, dtype=np.int64),
            node_b=np.asarray(idx_b, dtype=np.int64),
            normal=normals,
            is_junction=np.asarray(junction, dtype=np.bool_),
        )

    pairs = (
        make_pair(0, 1, (1.0, 0.0)),   # x = 0.5, bottom
        make_pair(2, 3, (1.0, 0.0)),   # x = 0.5, top
        make_pair(0, 2, (0.0, 1.0)),   # y = 0.5, left
        make_pair(1, 3, (0.0, 1.0)),   # y = 0.5, right
    )

    return SpatialOperator(
        name=f"rect_2x2_M{degree}",
        dim=2,
        degree=degree,
        n_nodes_per_axis=degree + 1,
        coords=coords,
        laplacian=laplacian,
        grad_mats=grad_mats,
        boundary_mask=boundary_mask,
        lgl_weights_nd=w_nd,
        jacobian_det=jac_det,
        block_ids=block_ids,
        block_shapes=tuple(blk.block_shapes[0] for blk in blocks),
        interface=InterfaceSpec(mode=mode, pairs=pairs),  # type: ignore[arg-type]
        geometry_status="exact_paper",
        is_reconstructed=False,
        provenance_note="Synthetic 2x2 unit square multi-block test operator",
    )


@pytest.mark.parametrize("use_sparse", [False, True])
def test_multiblock_c0_value_normal_flux_and_corner_junction(use_sparse: bool) -> None:
    op = _build_synthetic_2x2_multiblock_unit_square(
        degree=6, mode="c0_value_and_normal_flux", use_sparse=use_sparse
    )
    n_dof = op.coords.shape[0]

    # Verify non-mutation of inputs and exact junction row handling
    a_orig = op.laplacian.copy() if sp.issparse(op.laplacian) else np.array(op.laplacian, copy=True)
    rhs_orig = np.arange(n_dof, dtype=np.float64)
    rhs_copy = rhs_orig.copy()
    bc = np.sin(op.coords[:, 0] + op.coords[:, 1])

    a_mod, rhs_mod = apply_dirichlet_and_interface_rows(a_orig, rhs_copy, op, bc)
    np.testing.assert_allclose(rhs_copy, rhs_orig)  # caller rhs unmutated
    if sp.issparse(a_orig):
        assert isinstance(a_mod, sp.csr_matrix)
        np.testing.assert_allclose(a_orig.toarray(), op.laplacian.toarray())
    else:
        np.testing.assert_allclose(a_orig, op.laplacian)

    # Check junction nodes at (0.5, 0.5): all 4 blocks meet there -> 3 value rows + 1 flux row
    j_nodes = np.flatnonzero(
        (np.abs(op.coords[:, 0] - 0.5) < 1e-11) & (np.abs(op.coords[:, 1] - 0.5) < 1e-11)
    )
    assert j_nodes.shape == (4,)
    a_dense = a_mod.toarray() if sp.issparse(a_mod) else a_mod
    value_row_count = 0
    flux_row_count = 0
    for j in j_nodes:
        row = a_dense[j]
        nz = np.flatnonzero(np.abs(row) > 1e-14)
        if nz.size == 2 and np.allclose(np.sort(row[nz]), [-1.0, 1.0]):
            value_row_count += 1
        else:
            flux_row_count += 1
    assert value_row_count == 3
    assert flux_row_count == 1
    assert np.linalg.cond(a_dense) < 1e8  # non-singular coupled operator

    # Solve genuine linear & nonlinear PDEs on the 4-block coupled operator and check O(tau^2) convergence
    for test_id in ("test1_2d", "test3_2d"):
        prob = get_problem_spec(test_id, 0.4, 0.6)
        errs: list[float] = []
        for n_steps in (8, 16):
            res = solve_fractional_cable(
                prob, op, n_steps=n_steps, config=SolverConfig(use_sparse=use_sparse)
            )
            v_ex = prob.exact_fn(op.coords, prob.t_final)
            metrics = compute_error_metrics(v_ex, res.v_final, op)
            errs.append(metrics.rms)
            # Continuity across all 4 junction nodes
            j_vals = res.v_final[j_nodes]
            assert np.max(np.abs(j_vals - j_vals[0])) < 1e-12
        assert errs[1] < 2.5e-3
        co = compute_convergence_orders(errs, [8, 16])[1]
        assert co is not None and co > 1.85


def test_decoupled_exact_dirichlet_and_solver_validation() -> None:
    op_dec = _build_synthetic_2x2_multiblock_unit_square(
        degree=5, mode="decoupled_exact_dirichlet", use_sparse=False
    )
    n_dof = op_dec.coords.shape[0]
    a = np.eye(n_dof, dtype=np.float64) * 2.0
    rhs = np.zeros(n_dof, dtype=np.float64)
    bc = np.ones(n_dof, dtype=np.float64)
    exact_iface = np.full(n_dof, 3.5, dtype=np.float64)

    with pytest.raises(ValueError):
        apply_dirichlet_and_interface_rows(a, rhs, op_dec, bc, exact_values_for_decoupled=None)

    a_mod, rhs_mod = apply_dirichlet_and_interface_rows(
        a, rhs, op_dec, bc, exact_values_for_decoupled=exact_iface
    )
    assert np.allclose(rhs_mod[op_dec.boundary_mask], 1.0)
    # Interior interface nodes receive exact_iface = 3.5
    iface_interior = np.flatnonzero(
        ~op_dec.boundary_mask
        & ((np.abs(op_dec.coords[:, 0] - 0.5) < 1e-11) | (np.abs(op_dec.coords[:, 1] - 0.5) < 1e-11))
    )
    assert iface_interior.size > 0
    assert np.allclose(rhs_mod[iface_interior], 3.5)
    assert np.allclose(np.asarray(a_mod)[iface_interior, iface_interior], 1.0)

    # Validation checks on solve_fractional_cable
    prob2d = get_problem_spec("test1_2d", 0.5, 0.5)
    prob3d = get_problem_spec("test1_3d", 0.5, 0.5)
    op2d = build_rectangular_operator([(0.0, 1.0), (0.0, 1.0)], degree=4)

    with pytest.raises(TypeError):
        solve_fractional_cable(prob2d, op2d, n_steps=True)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        solve_fractional_cable(prob2d, op2d, n_steps=0)
    with pytest.raises(ValueError):
        solve_fractional_cable(prob3d, op2d, n_steps=4)
    with pytest.raises(ValueError):
        solve_fractional_cable(prob2d, op2d, n_steps=4, snapshot_steps=(5,))
    with pytest.raises(ValueError):
        solve_fractional_cable(
            prob2d, op2d, n_steps=4, config=SolverConfig(newton_tol=0.0)
        )


def test_open_4_node_junction_chain_and_boundary_mask_validation() -> None:
    # 1. Direct adversarial open 4-node junction chain (0,1)-(2,3)-(0,2) without closing (1,3)
    coords4 = np.zeros((4, 2), dtype=np.float64)
    grad_x = np.diag([1.0, 2.0, 3.0, 4.0])
    grad_y = np.diag([0.5, -0.5, 0.25, -0.25])
    chain_pairs = (
        InterfacePair(
            node_a=np.array([0], dtype=np.int64),
            node_b=np.array([1], dtype=np.int64),
            normal=np.array([[1.0, 0.0]], dtype=np.float64),
            is_junction=np.array([True], dtype=np.bool_),
        ),
        InterfacePair(
            node_a=np.array([2], dtype=np.int64),
            node_b=np.array([3], dtype=np.int64),
            normal=np.array([[1.0, 0.0]], dtype=np.float64),
            is_junction=np.array([True], dtype=np.bool_),
        ),
        InterfacePair(
            node_a=np.array([0], dtype=np.int64),
            node_b=np.array([2], dtype=np.int64),
            normal=np.array([[0.0, 1.0]], dtype=np.float64),
            is_junction=np.array([True], dtype=np.bool_),
        ),
    )
    op_chain = SpatialOperator(
        name="open_4_node_chain",
        dim=2,
        degree=1,
        n_nodes_per_axis=2,
        coords=coords4,
        laplacian=np.eye(4, dtype=np.float64),
        grad_mats=(grad_x, grad_y),
        boundary_mask=np.zeros(4, dtype=np.bool_),
        lgl_weights_nd=np.ones(4, dtype=np.float64),
        jacobian_det=np.ones(4, dtype=np.float64),
        block_ids=np.array([0, 1, 2, 3], dtype=np.int64),
        block_shapes=((2, 2),) * 4,
        interface=InterfaceSpec(mode="c0_value_and_normal_flux", pairs=chain_pairs),
        geometry_status="reconstructed_blocked",
        is_reconstructed=True,
        provenance_note="Open 4-node junction chain regression test",
    )
    a_chain, rhs_chain = apply_dirichlet_and_interface_rows(
        np.eye(4, dtype=np.float64),
        np.zeros(4, dtype=np.float64),
        op_chain,
        np.zeros(4, dtype=np.float64),
    )
    a_dense = np.asarray(a_chain, dtype=np.float64)
    value_count = 0
    flux_count = 0
    for row in a_dense:
        nz = np.flatnonzero(np.abs(row) > 1e-14)
        if nz.size == 2 and np.allclose(np.sort(row[nz]), [-1.0, 1.0]):
            value_count += 1
        else:
            flux_count += 1
    assert value_count == 3
    assert flux_count == 1
    assert rhs_chain.shape == (4,)
    assert np.linalg.cond(a_dense) < 1e3

    # 2. Full 2x2 PDE solve with open chain at (0.5, 0.5) (remove junction node from pair (1, 3))
    op_full = _build_synthetic_2x2_multiblock_unit_square(
        degree=6, mode="c0_value_and_normal_flux", use_sparse=False
    )
    assert op_full.interface is not None
    p01, p23, p02, p13 = op_full.interface.pairs
    keep_p13 = ~p13.is_junction | (
        (np.abs(op_full.coords[p13.node_a, 0] - 0.5) > 1e-11)
        | (np.abs(op_full.coords[p13.node_a, 1] - 0.5) > 1e-11)
    )
    p13_open = InterfacePair(
        node_a=p13.node_a[keep_p13],
        node_b=p13.node_b[keep_p13],
        normal=p13.normal[keep_p13],
        is_junction=p13.is_junction[keep_p13],
    )
    op_open_2x2 = SpatialOperator(
        name="rect_2x2_open_chain",
        dim=op_full.dim,
        degree=op_full.degree,
        n_nodes_per_axis=op_full.n_nodes_per_axis,
        coords=op_full.coords,
        laplacian=op_full.laplacian,
        grad_mats=op_full.grad_mats,
        boundary_mask=op_full.boundary_mask,
        lgl_weights_nd=op_full.lgl_weights_nd,
        jacobian_det=op_full.jacobian_det,
        block_ids=op_full.block_ids,
        block_shapes=op_full.block_shapes,
        interface=InterfaceSpec(mode="c0_value_and_normal_flux", pairs=(p01, p23, p02, p13_open)),
        geometry_status=op_full.geometry_status,
        is_reconstructed=op_full.is_reconstructed,
        provenance_note=op_full.provenance_note,
    )
    j_nodes = np.flatnonzero(
        (np.abs(op_open_2x2.coords[:, 0] - 0.5) < 1e-11)
        & (np.abs(op_open_2x2.coords[:, 1] - 0.5) < 1e-11)
    )
    assert j_nodes.shape == (4,)
    prob = get_problem_spec("test1_2d", 0.5, 0.5)
    res = solve_fractional_cable(prob, op_open_2x2, n_steps=8)
    j_vals = res.v_final[j_nodes]
    assert np.max(np.abs(j_vals - j_vals[0])) < 1e-12
    metrics = compute_error_metrics(prob.exact_fn(op_open_2x2.coords, prob.t_final), res.v_final, op_open_2x2)
    assert metrics.rms < 2e-3

    # 3. boundary_mask shape validation in apply_dirichlet_and_interface_rows & solve_fractional_cable
    prob2d = get_problem_spec("test1_2d", 0.5, 0.5)
    op2d = build_rectangular_operator([(0.0, 1.0), (0.0, 1.0)], degree=4)
    n_dof = op2d.coords.shape[0]
    bad_spatial = SpatialOperator(
        name="bad_mask",
        dim=op2d.dim,
        degree=op2d.degree,
        n_nodes_per_axis=op2d.n_nodes_per_axis,
        coords=op2d.coords,
        laplacian=op2d.laplacian,
        grad_mats=op2d.grad_mats,
        boundary_mask=np.zeros(n_dof - 1, dtype=np.bool_),
        lgl_weights_nd=op2d.lgl_weights_nd,
        jacobian_det=op2d.jacobian_det,
        block_ids=op2d.block_ids,
        block_shapes=op2d.block_shapes,
        interface=None,
        geometry_status="exact_paper",
        is_reconstructed=False,
        provenance_note="Invalid boundary_mask shape test",
    )
    with pytest.raises(ValueError, match="boundary_mask"):
        apply_dirichlet_and_interface_rows(
            np.eye(n_dof, dtype=np.float64),
            np.zeros(n_dof, dtype=np.float64),
            bad_spatial,
            np.zeros(n_dof, dtype=np.float64),
        )
    with pytest.raises(ValueError, match="boundary_mask"):
        solve_fractional_cable(prob2d, bad_spatial, n_steps=4)
