"""Independent BDF2–WSGD Legendre finite block reproduction package."""

from __future__ import annotations

from .bdf2 import (
    bdf2_history_rhs,
    build_bdf2_lhs_matrix,
    build_step1_system,
)
from .lgl import (
    legendre_diff_matrix,
    lgl_nodes_weights,
)
from .manufactured import (
    eval_continuous_residual,
    eval_forcing,
    get_problem_spec,
    verify_test4_laplacian,
)
from .metrics import (
    compute_convergence_orders,
    compute_error_metrics,
)
from .rectangular import (
    build_rectangular_operator,
)
from .solver import (
    apply_dirichlet_and_interface_rows,
    solve_fractional_cable,
)
from .types import (
    BoolArray,
    CouplingMode,
    ErrorMetrics,
    FloatArray,
    ForcingConvention,
    GeometryStatus,
    IntArray,
    InterfacePair,
    InterfaceSpec,
    MatrixLike,
    ProblemSpec,
    SolveResult,
    SolverConfig,
    SpatialOperator,
    Step1Scheme,
)
from .wsgd import (
    gl_coefficients,
    wsgd_history_convolution,
    wsgd_weights,
)

__version__ = "0.1.0"

__all__ = [
    "__version__",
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
    "apply_dirichlet_and_interface_rows",
    "bdf2_history_rhs",
    "build_bdf2_lhs_matrix",
    "build_rectangular_operator",
    "build_step1_system",
    "compute_convergence_orders",
    "compute_error_metrics",
    "eval_continuous_residual",
    "eval_forcing",
    "get_problem_spec",
    "gl_coefficients",
    "legendre_diff_matrix",
    "lgl_nodes_weights",
    "solve_fractional_cable",
    "verify_test4_laplacian",
    "wsgd_history_convolution",
    "wsgd_weights",
]
