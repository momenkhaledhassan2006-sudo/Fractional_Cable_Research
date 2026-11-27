"""Locked shared interfaces, type aliases, and governance types.

Global Conventions (Locked Across All 11 Modules)
------------------------------------------------
1. 1D LGL Node Ordering:
   Descending Gauss-Lobatto-Legendre nodes x_0 = +1.0 > x_1 > ... > x_M = -1.0
   of length M + 1 (n_nodes_per_axis = degree + 1), matching Def. 2.1 of paper.pdf
   (D[0, 0] = +M*(M+1)/4, D[M, M] = -M*(M+1)/4).

2. Tensor-Product Flattening:
   Strict C-order (``indexing="ij"``, ``.ravel(order="C")``):
   - 2D: ``idx = i * ny + j``, ``coords[idx] = [x[i], y[j]]``;
         ``D_x = kron(D_x_1d, I_ny)``, ``D_y = kron(I_nx, D_y_1d)``.
   - 3D: ``idx = (i * ny + j) * nz + k``, ``coords[idx] = [x[i], y[j], z[k]]``;
         ``D_x = kron3(D_x_1d, I_ny, I_nz)``,
         ``D_y = kron3(I_nx, D_y_1d, I_nz)``,
         ``D_z = kron3(I_nx, I_ny, D_z_1d)``.

3. Multi-Block Global DOF Ordering:
   Concatenation of per-block flattened arrays. Adjacent interface nodes are
   retained per block and paired via ``InterfaceSpec`` (``InterfacePair``) so
   the solver can enforce C0 value and normal-flux continuity (or diagnostic
   decoupled Dirichlet constraints) without duplicating coupling logic inside
   geometry modules.

4. Nonlinear Reaction Placement (Phi):
   Calibrated 2D default places Phi on the LHS (``"lhs_phi"``) alongside the
   paper's printed forcing ``f_paper``:
   ``A @ V + tau * Phi(V) = B``.
   Diagnostic RHS conventions (``"rhs_phi_printed"``, ``"rhs_phi_consistent"``)
   and alternative Step 1 schemes remain explicitly selectable and labelled.

5. Geometry Provenance:
   Every ``SpatialOperator`` carries ``geometry_status``
   (``"exact_paper"`` vs ``"reconstructed_blocked"``), ``is_reconstructed``,
   and ``provenance_note`` so missing or reconstructed 3D/FBM configurations are
   never misrepresented as authors' published configurations.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Literal

import numpy as np
from numpy.typing import NDArray
from scipy.sparse import sparray, spmatrix

FloatArray = NDArray[np.float64]
BoolArray = NDArray[np.bool_]
IntArray = NDArray[np.int64]
MatrixLike = FloatArray | spmatrix | sparray

ForcingConvention = Literal["lhs_phi", "rhs_phi_printed", "rhs_phi_consistent"]
Step1Scheme = Literal[
    "linear_full_weight",
    "implicit_newton_full_weight",
    "printed_half_weight_cn_midpoint",
    "printed_half_weight_cn_avg",
]
GeometryStatus = Literal["exact_paper", "reconstructed_blocked"]
CouplingMode = Literal["c0_value_and_normal_flux", "decoupled_exact_dirichlet"]


@dataclass(frozen=True)
class InterfacePair:
    """Pairs matching interface nodes between block_a and block_b."""

    node_a: IntArray        # shape (n_iface,) global DOF indices in block_a
    node_b: IntArray        # shape (n_iface,) global DOF indices in block_b
    normal: FloatArray      # shape (n_iface, dim) unit normal from block_a to block_b
    is_junction: BoolArray  # shape (n_iface,) True at multi-block corner junctions


@dataclass(frozen=True)
class InterfaceSpec:
    """Inter-block coupling specification across shared finite-block interfaces."""

    mode: CouplingMode
    pairs: tuple[InterfacePair, ...]


@dataclass(frozen=True)
class SpatialOperator:
    """Discrete spatial operator and geometric provenance metadata."""

    name: str
    dim: Literal[2, 3]
    degree: int                                # M (nominal polynomial degree)
    n_nodes_per_axis: int                      # M+1 (or M in diagnostic node-count tests)
    coords: FloatArray                         # shape (n_dof, dim)
    laplacian: MatrixLike                      # shape (n_dof, n_dof), Delta^(2)
    grad_mats: tuple[MatrixLike, ...]          # (D_x, D_y) or (D_x, D_y, D_z)
    boundary_mask: BoolArray                   # shape (n_dof,) exterior Dirichlet nodes
    lgl_weights_nd: FloatArray                 # shape (n_dof,) tensor-product reference weights
    jacobian_det: FloatArray | None            # shape (n_dof,) |J| on FBM; None/const on rect
    block_ids: IntArray                        # shape (n_dof,)
    block_shapes: tuple[tuple[int, ...], ...]  # per-block grid shape, e.g. ((M+1, M+1),)
    interface: InterfaceSpec | None
    geometry_status: GeometryStatus
    is_reconstructed: bool
    provenance_note: str


@dataclass(frozen=True)
class ProblemSpec:
    """Analytical specification of a manufactured or PDE test problem."""

    problem_id: str
    dim: Literal[2, 3]
    alpha: float
    beta: float
    t_final: float
    is_linear: bool
    exact_fn: Callable[[FloatArray, float], FloatArray]             # (coords (N,d), t) -> (N,)
    forcing_paper_fn: Callable[[FloatArray, float], FloatArray]
    linear_operator_fn: Callable[[FloatArray, float], FloatArray]   # L[v](coords, t)
    phi_fn: Callable[[FloatArray], FloatArray]
    phi_prime_fn: Callable[[FloatArray], FloatArray]
    initial_fn: Callable[[FloatArray], FloatArray]                  # t=0 -> 0


@dataclass(frozen=True)
class SolverConfig:
    """Configuration for time stepping, Phi convention, and Newton iteration."""

    forcing_convention: ForcingConvention = "lhs_phi"
    step1_scheme: Step1Scheme = "linear_full_weight"
    newton_tol: float = 1e-12
    newton_max_iter: int = 10
    newton_norm: Literal["inf_abs", "inf_rel"] = "inf_abs"
    use_sparse: bool = False


@dataclass
class SolveResult:
    """Numerical solution and solver telemetry returned by a PDE run."""

    v_final: FloatArray               # shape (n_dof,) at t=T
    cpu_seconds: float
    n_steps: int
    tau: float
    newton_iters_per_step: list[int]
    max_newton_corr: float
    config: SolverConfig
    snapshots: dict[int, FloatArray] = field(default_factory=dict)


@dataclass(frozen=True)
class ErrorMetrics:
    """Candidate discrete error norms evaluated against an exact solution."""

    rms: float                        # plain RMS over all n_dof nodes (canonical 2D rect)
    l2_lgl: float | None              # sqrt(sum(w_nd * |J| * e^2))
    l2_area_normalized: float | None  # l2_lgl / sqrt(domain_measure)
    linf: float                       # max(|e|)
    domain_measure: float | None


__all__ = [
    "BoolArray",
    "CouplingMode",
    "ErrorMetrics",
    "FloatArray",
    "ForcingConvention",
    "GeometryStatus",
    "IntArray",
    "InterfacePair",
    "InterfaceSpec",
    "MatrixLike",
    "ProblemSpec",
    "SolveResult",
    "SolverConfig",
    "SpatialOperator",
    "Step1Scheme",
]
