"""Independent BDF2–WSGD Legendre finite block reproduction package."""

from __future__ import annotations

from .bdf2 import (
    bdf2_history_rhs,
    build_bdf2_lhs_matrix,
    build_step1_system,
)
from .experiments import (
    RECORD_FIELDNAMES,
    build_spatial_operator_from_spec,
    run_convergence_studies,
    run_experiment_suite,
    run_paper_manifest,
    run_single_experiment,
)
from .fbm_2d import (
    REFERENCE_SEEDS_2D,
    build_fbm_2d_multiblock,
    build_fbm_2d_single_block,
    get_domain_2d_presets,
    shape_functions_2d,
)
from .fbm_3d import (
    REFERENCE_SEEDS_3D,
    build_fbm_3d_multiblock,
    build_fbm_3d_single_block,
    get_domain_3d_presets,
    shape_functions_3d,
)
from .figures_export import (
    FIGURE_SPECS,
    generate_all_figures,
    generate_figure,
    marching_tetrahedra_isosurface,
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
    "FIGURE_SPECS",
    "FloatArray",
    "ForcingConvention",
    "GeometryStatus",
    "IntArray",
    "InterfacePair",
    "InterfaceSpec",
    "MatrixLike",
    "ProblemSpec",
    "RECORD_FIELDNAMES",
    "REFERENCE_SEEDS_2D",
    "REFERENCE_SEEDS_3D",
    "SolveResult",
    "SolverConfig",
    "SpatialOperator",
    "Step1Scheme",
    "apply_dirichlet_and_interface_rows",
    "bdf2_history_rhs",
    "build_bdf2_lhs_matrix",
    "build_fbm_2d_multiblock",
    "build_fbm_2d_single_block",
    "build_fbm_3d_multiblock",
    "build_fbm_3d_single_block",
    "build_rectangular_operator",
    "build_spatial_operator_from_spec",
    "build_step1_system",
    "compute_convergence_orders",
    "compute_error_metrics",
    "eval_continuous_residual",
    "eval_forcing",
    "generate_all_figures",
    "generate_figure",
    "get_domain_2d_presets",
    "get_domain_3d_presets",
    "get_problem_spec",
    "gl_coefficients",
    "legendre_diff_matrix",
    "lgl_nodes_weights",
    "marching_tetrahedra_isosurface",
    "run_convergence_studies",
    "run_experiment_suite",
    "run_paper_manifest",
    "run_single_experiment",
    "shape_functions_2d",
    "shape_functions_3d",
    "solve_fractional_cable",
    "verify_test4_laplacian",
    "wsgd_history_convolution",
    "wsgd_weights",
]
