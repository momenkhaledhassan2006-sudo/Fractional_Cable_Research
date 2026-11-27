"""Module 11: Publication-grade figure generation and manifest export.

Generates all 16 paper figures (``Fig01``--``Fig16``), contradiction/topology
companions (``Fig15b_omega5_solid_stated``, ``Fig16b_omega6_7block_M10``), and
supplementary convergence/diagnostic figures (``FigS1``--``FigS3``) in both
300-DPI raster PNG and vector PDF formats, along with
``figures_manifest_report.json``.

Governance & Integrity Rules
----------------------------
- Figs. 1--4 are rendered strictly from documented definitions
  (``REFERENCE_SEEDS_2D``, ``REFERENCE_SEEDS_3D``, and Section 3.4 analytic
  domain equations).
- Figs. 5--16, companion figures, and supplementary figures are rendered
  strictly from computed outputs in ``results/`` (``paper_tables_summary.json``,
  ``diagnostics_summary.json``, ``convergence_studies.json``, and
  ``results/fields/*.npz``) with zero hardcoded paper benchmark errors, CPU
  times, or solution coordinates.
- Unresolved, hardware-dependent, and ``reconstructed_blocked`` items are
  labeled transparently on the figures and in ``figures_manifest_report.json``.
- Clean-room imports only: Python stdlib, ``numpy``, ``matplotlib``, and
  intra-package modules.
"""

from __future__ import annotations

from collections.abc import Sequence
from datetime import datetime, timezone
import json
import logging
import math
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.figure import Figure
from matplotlib.patches import PathPatch
from matplotlib.path import Path as MplPath
import matplotlib.pyplot as plt
import numpy as np

from .fbm_2d import REFERENCE_SEEDS_2D
from .fbm_3d import REFERENCE_SEEDS_3D
from .types import FloatArray, IntArray

# ---------------------------------------------------------------------------
# Figure specification registry (aligned with research/figure_manifest.csv)
# ---------------------------------------------------------------------------

FIGURE_SPECS: dict[str, dict[str, Any]] = {
    "Fig01": {
        "figure_id": "Fig01",
        "paper_fig": "Fig. 1",
        "category": "schematic",
        "title": "Isoparametric 2D 8-node and 3D 20-node serendipity reference elements",
        "domain": "[-1,1]^2 and [-1,1]^3",
        "provenance": "exact_paper",
        "experiment_id": None,
        "alpha": None,
        "beta": None,
        "resolution_M": None,
        "source_files": ["src/fractional_cable/fbm_2d.py", "src/fractional_cable/fbm_3d.py"],
    },
    "Fig02": {
        "figure_id": "Fig02",
        "paper_fig": "Fig. 2",
        "category": "schematic",
        "title": "Trapezoidal (Omega_1) and curvilinear quadrilateral (Omega_2) domains",
        "domain": "Omega_1 and Omega_2 (Sec. 3.4)",
        "provenance": "exact_paper",
        "experiment_id": None,
        "alpha": None,
        "beta": None,
        "resolution_M": None,
        "source_files": ["paper.pdf (Sec. 3.4)"],
    },
    "Fig03": {
        "figure_id": "Fig03",
        "paper_fig": "Fig. 3",
        "category": "schematic",
        "title": "Nonconvex L-shaped (Omega_3) and annular ring (Omega_4) domains",
        "domain": "Omega_3 and Omega_4 (Sec. 3.4)",
        "provenance": "exact_paper",
        "experiment_id": None,
        "alpha": None,
        "beta": None,
        "resolution_M": None,
        "source_files": ["paper.pdf (Sec. 3.4)"],
    },
    "Fig04": {
        "figure_id": "Fig04",
        "paper_fig": "Fig. 4",
        "category": "schematic",
        "title": "Stated solid quarter-cylinder (Omega_5) and sphere (Omega_6) geometries",
        "domain": "Omega_5 (solid 0<=r<=1) and Omega_6 (Sec. 3.4)",
        "provenance": "exact_paper",
        "experiment_id": None,
        "alpha": None,
        "beta": None,
        "resolution_M": None,
        "source_files": ["paper.pdf (Sec. 3.4)"],
        "note": "Paper text/Fig. 4 states solid Omega_5; contradicts Fig. 15 hollow rendering (see Fig15/Fig15b).",
    },
    "Fig05": {
        "figure_id": "Fig05",
        "paper_fig": "Fig. 5",
        "category": "computed_2d_rect",
        "table_ref": "Table 3",
        "experiment_id": "T1_2D_T3_a05_b05",
        "domain": "[0,1]^2",
        "provenance": "calibrated_inference",
        "alpha": 0.5,
        "beta": 0.5,
        "resolution_M": [4, 8, 16, 32],
        "field_npz": "fields/T1_2D_T3_a05_b05_M32.npz",
    },
    "Fig06": {
        "figure_id": "Fig06",
        "paper_fig": "Fig. 6",
        "category": "computed_2d_rect",
        "table_ref": "Table 3",
        "experiment_id": "T1_2D_T3_a05_b05",
        "domain": "[0,1]^2",
        "provenance": "calibrated_inference",
        "alpha": 0.5,
        "beta": 0.5,
        "resolution_M": [4, 8, 16, 32],
        "field_npz": "fields/T1_2D_T3_a05_b05_M32.npz",
        "note": "CPU(s) is measured on local hardware; surface labeled accurately as V^N(x,y,T).",
    },
    "Fig07": {
        "figure_id": "Fig07",
        "paper_fig": "Fig. 7",
        "category": "computed_3d_rect",
        "table_ref": "Table 6",
        "experiment_id": "T1_3D_T6_a06_b09",
        "domain": "[0,1]^3",
        "provenance": "exact_paper_domain_blocked_norm",
        "alpha": 0.6,
        "beta": 0.9,
        "resolution_M": [5, 10, 15, 20],
        "field_npz": "fields/T1_3D_T6_a06_b09_M20.npz",
        "note": "3D discrete norm BLOCKED; right-panel M=20 explicitly labeled (unstated in paper).",
    },
    "Fig08": {
        "figure_id": "Fig08",
        "paper_fig": "Fig. 8",
        "category": "computed_3d_rect",
        "table_ref": "Table 6",
        "experiment_id": "T1_3D_T6_a06_b09",
        "domain": "[0,1]^3",
        "provenance": "exact_paper_domain_blocked_norm",
        "alpha": 0.6,
        "beta": 0.9,
        "resolution_M": [5, 10, 15, 20],
        "field_npz": "fields/T1_3D_T6_a06_b09_M20.npz",
        "note": "Hardware-dependent CPU(s); right-panel M=20 explicitly labeled (unstated in paper).",
    },
    "Fig09": {
        "figure_id": "Fig09",
        "paper_fig": "Fig. 9",
        "category": "computed_2d_rect",
        "table_ref": "Table 7",
        "experiment_id": "T2_2D_T7_a03_b03",
        "domain": "[0,pi]^2",
        "provenance": "calibrated_inference",
        "alpha": 0.3,
        "beta": 0.3,
        "resolution_M": [10, 20, 30, 40],
        "field_npz": "fields/T2_2D_T7_a03_b03_M40.npz",
    },
    "Fig10": {
        "figure_id": "Fig10",
        "paper_fig": "Fig. 10",
        "category": "computed_3d_rect",
        "table_ref": "Table 8",
        "experiment_id": "T2_3D_T8_a01_b03",
        "domain": "[0,pi]^3",
        "provenance": "exact_paper_domain_blocked_norm",
        "alpha": 0.1,
        "beta": 0.3,
        "resolution_M": [5, 10, 15, 20],
        "field_npz": "fields/T2_3D_T8_a01_b03_M20.npz",
        "note": "3D discrete norm BLOCKED; right-panel M=20 explicitly labeled (unstated in paper).",
    },
    "Fig11": {
        "figure_id": "Fig11",
        "paper_fig": "Fig. 11",
        "category": "computed_2d_fbm",
        "table_ref": "Table 9",
        "experiment_id": "T3_2D_Omega1_T9_a04_b08",
        "domain": "Omega_1 (4-block 2x2 trapezoid)",
        "provenance": "reconstructed_blocked",
        "alpha": 0.4,
        "beta": 0.8,
        "resolution_M": 32,
        "field_npz": "fields/T3_2D_Omega1_default_reconstructed_a04_b08_M32.npz",
    },
    "Fig12": {
        "figure_id": "Fig12",
        "paper_fig": "Fig. 12",
        "category": "computed_2d_fbm",
        "table_ref": "Table 10",
        "experiment_id": "T3_2D_Omega2_T10_a05_b05",
        "domain": "Omega_2 (2-block curvilinear quad)",
        "provenance": "reconstructed_blocked",
        "alpha": 0.5,
        "beta": 0.5,
        "resolution_M": 32,
        "field_npz": "fields/T3_2D_Omega2_default_reconstructed_a05_b05_M32.npz",
    },
    "Fig13": {
        "figure_id": "Fig13",
        "paper_fig": "Fig. 13",
        "category": "computed_2d_fbm",
        "table_ref": "Table 11",
        "experiment_id": "T3_2D_Omega3_T11_a025_b075",
        "domain": "Omega_3 (3-block coupled L-shape)",
        "provenance": "reconstructed_blocked",
        "alpha": 0.25,
        "beta": 0.75,
        "resolution_M": 32,
        "field_npz": "fields/T3_2D_Omega3_default_reconstructed_a025_b075_M32.npz",
    },
    "Fig14": {
        "figure_id": "Fig14",
        "paper_fig": "Fig. 14",
        "category": "computed_2d_fbm",
        "table_ref": "Table 12",
        "experiment_id": "T3_2D_Omega4_T12_a05_b025",
        "domain": "Omega_4 (8-block octant ring)",
        "provenance": "reconstructed_blocked",
        "alpha": 0.5,
        "beta": 0.25,
        "resolution_M": 32,
        "field_npz": "fields/T3_2D_Omega4_8_block_octant_a05_b025_M32.npz",
    },
    "Fig15": {
        "figure_id": "Fig15",
        "paper_fig": "Fig. 15",
        "category": "computed_3d_fbm",
        "table_ref": "Table 13",
        "experiment_id": "T4_3D_Omega5_T13_a02_b08",
        "domain": "Omega_5 (hollow quarter-annulus inferred from Fig. 15)",
        "provenance": "reconstructed_blocked",
        "alpha": 0.2,
        "beta": 0.8,
        "resolution_M": 20,
        "isovalue": 9.245e-02,
        "field_npz": "fields/T4_3D_omega5_hollow_fig15_inferred_a02_b08_M20.npz",
        "note": "Inferred hollow geometry matching Fig. 15 negative colorbar; M=20 unstated in paper. See Fig15b for stated solid geometry.",
    },
    "Fig15b_omega5_solid_stated": {
        "figure_id": "Fig15b_omega5_solid_stated",
        "paper_fig": "Fig. 15 (Contradiction Companion)",
        "category": "companion_3d_fbm",
        "table_ref": "Table 13 (Diagnostic)",
        "experiment_id": "T4_3D_Omega5_T13_a02_b08",
        "domain": "Omega_5 (stated solid quarter-cylinder 0<=r<=1, Sec. 3.4/Fig. 4)",
        "provenance": "reconstructed_blocked",
        "alpha": 0.2,
        "beta": 0.8,
        "resolution_M": 20,
        "isovalue": 9.245e-02,
        "field_npz": "fields/T4_3D_omega5_solid_stated_a02_b08_M20.npz",
        "note": "Documents paper contradiction: v >= 0 everywhere on stated solid Omega_5, incompatible with Fig. 15 negative colorbar.",
    },
    "Fig16": {
        "figure_id": "Fig16",
        "paper_fig": "Fig. 16",
        "category": "computed_3d_fbm",
        "table_ref": "Table 14",
        "experiment_id": "T4_3D_Omega6_T14_a05_b08",
        "domain": "Omega_6 (single-block inferred sphere)",
        "provenance": "reconstructed_blocked",
        "alpha": 0.5,
        "beta": 0.8,
        "resolution_M": 20,
        "isovalue": 7.879e-01,
        "field_npz": "fields/T4_3D_omega6_single_block_inferred_a05_b08_M20.npz",
        "note": "Single 20-node block inferred from Fig. 16 corner seam; M=20 unstated in paper. See Fig16b for 7-block comparison.",
    },
    "Fig16b_omega6_7block_M10": {
        "figure_id": "Fig16b_omega6_7block_M10",
        "paper_fig": "Fig. 16 (7-Block Companion)",
        "category": "companion_3d_fbm",
        "table_ref": "Table 14 (Diagnostic)",
        "experiment_id": "T4_3D_Omega6_T14_a05_b08",
        "domain": "Omega_6 (7-block cubed-sphere, independent reconstruction)",
        "provenance": "reconstructed_blocked",
        "alpha": 0.5,
        "beta": 0.8,
        "resolution_M": 10,
        "isovalue": 7.879e-01,
        "field_npz": "fields/T4_3D_omega6_7block_cubed_sphere_a05_b08_M10.npz",
        "note": "Independent 7-block cubed-sphere (NOT from paper.pdf) at M=10 showing improved sphere boundary fidelity.",
    },
    "FigS1_temporal_convergence": {
        "figure_id": "FigS1_temporal_convergence",
        "paper_fig": "Supplementary S1",
        "category": "supplementary",
        "title": "Separate temporal-only O(tau^2) convergence across 2D/3D and FBM domains",
        "domain": "rect_2d_01, rect_2d_0pi, omega3, rect_3d_01, omega5_hollow",
        "provenance": "computed_convergence_study",
        "alpha": "mixed",
        "beta": "mixed",
        "resolution_M": "fixed high M",
        "source_files": ["convergence_studies.json"],
    },
    "FigS2_spatial_convergence": {
        "figure_id": "FigS2_spatial_convergence",
        "paper_fig": "Supplementary S2",
        "category": "supplementary",
        "title": "Separate spatial-only p-refinement convergence across 2D/3D and FBM domains",
        "domain": "rect_2d_0pi, omega2, rect_3d_01, omega5_hollow, omega6_single",
        "provenance": "computed_convergence_study",
        "alpha": "mixed",
        "beta": "mixed",
        "resolution_M": "2..12 (2D) / 2..8 (3D)",
        "source_files": ["convergence_studies.json"],
    },
    "FigS3_forcing_diagnostics": {
        "figure_id": "FigS3_forcing_diagnostics",
        "paper_fig": "Supplementary S3",
        "category": "supplementary",
        "title": "Nonlinear forcing-convention comparison and continuous residuals (DEV-01)",
        "domain": "2D/3D rectangular and FBM nonlinear tests",
        "provenance": "computed_diagnostic",
        "alpha": "mixed",
        "beta": "mixed",
        "resolution_M": "diagnostic",
        "source_files": ["diagnostics_summary.json"],
    },
}

_PUB_RC_PARAMS: dict[str, Any] = {
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "serif"],
    "mathtext.fontset": "dejavuserif",
    "font.size": 10.0,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.2,
    "figure.titlesize": 11.0,
    "axes.linewidth": 0.8,
    "grid.alpha": 0.35,
    "grid.linestyle": "--",
    "savefig.dpi": 300,
}

# Kuhn 6-tetrahedra decomposition of unit cube vertices:
# 0:(0,0,0), 1:(1,0,0), 2:(1,1,0), 3:(0,1,0),
# 4:(0,0,1), 5:(1,0,1), 6:(1,1,1), 7:(0,1,1)
_KUHN_TETS: tuple[tuple[int, int, int, int], ...] = (
    (0, 1, 2, 6),
    (0, 2, 3, 6),
    (0, 3, 7, 6),
    (0, 7, 4, 6),
    (0, 4, 5, 6),
    (0, 5, 1, 6),
)


# ---------------------------------------------------------------------------
# Pure-NumPy 3D Isosurface Extraction (Marching Tetrahedra) & 3D Surface Helpers
# ---------------------------------------------------------------------------


def marching_tetrahedra_isosurface(
    coords_grid: FloatArray,
    values_grid: FloatArray,
    level: float,
) -> FloatArray:
    """Extract an isosurface triangle mesh from a structured curvilinear 3D block.

    Decomposes each hexahedral cell ``(nx-1) x (ny-1) x (nz-1)`` into 6
    face-conforming Kuhn tetrahedra and extracts exact linear-interpolated
    triangles for ``values == level`` in pure vectorized NumPy.

    Parameters
    ----------
    coords_grid:
        Physical coordinates of shape ``(nx, ny, nz, 3)``.
    values_grid:
        Scalar field values of shape ``(nx, ny, nz)``.
    level:
        Scalar isosurface level.

    Returns
    -------
    triangles:
        ``float64`` array of shape ``(n_tri, 3, 3)`` containing physical XYZ
        vertices for each extracted triangle.
    """
    c_arr = np.asarray(coords_grid, dtype=np.float64)
    v_arr = np.asarray(values_grid, dtype=np.float64)
    if c_arr.ndim != 4 or c_arr.shape[3] != 3:
        raise ValueError(f"coords_grid must have shape (nx, ny, nz, 3); got {c_arr.shape}")
    if v_arr.shape != c_arr.shape[:3]:
        raise ValueError(
            f"values_grid shape {v_arr.shape} must match coords_grid[:3] {c_arr.shape[:3]}"
        )
    nx, ny, nz = v_arr.shape
    if nx < 2 or ny < 2 or nz < 2:
        return np.empty((0, 3, 3), dtype=np.float64)

    # Build 8 hexahedral corner views of shape (nc, 3) and (nc,)
    c000 = c_arr[:-1, :-1, :-1].reshape(-1, 3)
    c100 = c_arr[1:, :-1, :-1].reshape(-1, 3)
    c110 = c_arr[1:, 1:, :-1].reshape(-1, 3)
    c010 = c_arr[:-1, 1:, :-1].reshape(-1, 3)
    c001 = c_arr[:-1, :-1, 1:].reshape(-1, 3)
    c101 = c_arr[1:, :-1, 1:].reshape(-1, 3)
    c111 = c_arr[1:, 1:, 1:].reshape(-1, 3)
    c011 = c_arr[:-1, 1:, 1:].reshape(-1, 3)
    hex_coords = np.stack([c000, c100, c110, c010, c001, c101, c111, c011], axis=1)

    v000 = v_arr[:-1, :-1, :-1].ravel()
    v100 = v_arr[1:, :-1, :-1].ravel()
    v110 = v_arr[1:, 1:, :-1].ravel()
    v010 = v_arr[:-1, 1:, :-1].ravel()
    v001 = v_arr[:-1, :-1, 1:].ravel()
    v101 = v_arr[1:, :-1, 1:].ravel()
    v111 = v_arr[1:, 1:, 1:].ravel()
    v011 = v_arr[:-1, 1:, 1:].ravel()
    hex_vals = np.stack([v000, v100, v110, v010, v001, v101, v111, v011], axis=1)

    tet_idx = np.asarray(_KUHN_TETS, dtype=np.int64)  # (6, 4)
    tet_coords = hex_coords[:, tet_idx, :].reshape(-1, 4, 3)  # (N_tet, 4, 3)
    tet_vals = (hex_vals[:, tet_idx] - float(level)).reshape(-1, 4)  # (N_tet, 4)

    # Slightly perturb exact zeros to avoid degenerate vertex-coincident zero-area edges
    zero_mask = tet_vals == 0.0
    if np.any(zero_mask):
        tet_vals = np.where(zero_mask, 1e-14, tet_vals)

    inside = tet_vals > 0.0
    n_pos = np.sum(inside, axis=1)

    active = (n_pos > 0) & (n_pos < 4)
    if not np.any(active):
        return np.empty((0, 3, 3), dtype=np.float64)

    tet_coords = tet_coords[active]
    tet_vals = tet_vals[active]
    inside = inside[active]
    n_pos = n_pos[active]

    # Canonicalize 3-positive -> 1-positive by flipping sign
    flip3 = n_pos == 3
    if np.any(flip3):
        tet_vals[flip3] = -tet_vals[flip3]
        inside[flip3] = ~inside[flip3]
        n_pos[flip3] = 1

    tris_list: list[FloatArray] = []

    def _interp_edge(
        p_a: FloatArray, p_b: FloatArray, d_a: FloatArray, d_b: FloatArray
    ) -> FloatArray:
        denom = d_a - d_b
        t = np.where(np.abs(denom) > 1e-30, d_a / denom, 0.5)
        t = np.clip(t, 0.0, 1.0)[:, None]
        return p_a + t * (p_b - p_a)

    # Case 1: 1 positive vertex, 3 negative vertices -> 1 triangle per tet
    mask1 = n_pos == 1
    if np.any(mask1):
        c1 = tet_coords[mask1]
        d1 = tet_vals[mask1]
        in1 = inside[mask1]
        order1 = np.argsort(~in1, axis=1)  # col 0 is positive, cols 1..3 negative
        rows1 = np.arange(c1.shape[0])[:, None]
        c1s = c1[rows1, order1]
        d1s = d1[rows1, order1]
        e0 = _interp_edge(c1s[:, 0], c1s[:, 1], d1s[:, 0], d1s[:, 1])
        e1 = _interp_edge(c1s[:, 0], c1s[:, 2], d1s[:, 0], d1s[:, 2])
        e2 = _interp_edge(c1s[:, 0], c1s[:, 3], d1s[:, 0], d1s[:, 3])
        tris_list.append(np.stack([e0, e1, e2], axis=1))

    # Case 2: 2 positive vertices, 2 negative vertices -> 2 triangles per tet
    mask2 = n_pos == 2
    if np.any(mask2):
        c2 = tet_coords[mask2]
        d2 = tet_vals[mask2]
        in2 = inside[mask2]
        order2 = np.argsort(~in2, axis=1)  # cols 0,1 positive; cols 2,3 negative
        rows2 = np.arange(c2.shape[0])[:, None]
        c2s = c2[rows2, order2]
        d2s = d2[rows2, order2]
        e00 = _interp_edge(c2s[:, 0], c2s[:, 2], d2s[:, 0], d2s[:, 2])
        e01 = _interp_edge(c2s[:, 0], c2s[:, 3], d2s[:, 0], d2s[:, 3])
        e10 = _interp_edge(c2s[:, 1], c2s[:, 2], d2s[:, 1], d2s[:, 2])
        e11 = _interp_edge(c2s[:, 1], c2s[:, 3], d2s[:, 1], d2s[:, 3])
        tris_list.append(np.stack([e00, e01, e11], axis=1))
        tris_list.append(np.stack([e00, e11, e10], axis=1))

    if not tris_list:
        return np.empty((0, 3, 3), dtype=np.float64)
    return np.concatenate(tris_list, axis=0)


def _extract_multiblock_isosurface(
    npz_data: dict[str, Any],
    level: float,
) -> FloatArray:
    """Run marching tetrahedra over every 3D block in a loaded ``.npz`` dict."""
    coords = np.asarray(npz_data["coords"], dtype=np.float64)
    v_num = np.asarray(npz_data["v_num"], dtype=np.float64)
    block_shapes = np.asarray(npz_data["block_shapes"], dtype=np.int64)

    all_tris: list[FloatArray] = []
    offset = 0
    for shape in block_shapes:
        nx, ny, nz = int(shape[0]), int(shape[1]), int(shape[2])
        n_blk = nx * ny * nz
        sl = slice(offset, offset + n_blk)
        c_grid = coords[sl].reshape((nx, ny, nz, 3), order="C")
        v_grid = v_num[sl].reshape((nx, ny, nz), order="C")
        tris = marching_tetrahedra_isosurface(c_grid, v_grid, level)
        if tris.shape[0] > 0:
            all_tris.append(tris)
        offset += n_blk

    if not all_tris:
        return np.empty((0, 3, 3), dtype=np.float64)
    return np.concatenate(all_tris, axis=0)


def _shade_isosurface_triangles(
    tris: FloatArray,
    base_rgb: tuple[float, float, float] = (0.08, 0.42, 0.85),
    light_dir: tuple[float, float, float] = (-0.5, -0.5, 0.7),
) -> FloatArray:
    """Compute directional diffuse + ambient RGBA colors for 3D triangles."""
    if tris.shape[0] == 0:
        return np.empty((0, 4), dtype=np.float64)
    e1 = tris[:, 1, :] - tris[:, 0, :]
    e2 = tris[:, 2, :] - tris[:, 0, :]
    normals = np.cross(e1, e2)
    norms = np.linalg.norm(normals, axis=1, keepdims=True)
    norms = np.where(norms > 1e-18, norms, 1.0)
    n_hat = normals / norms
    l_vec = np.asarray(light_dir, dtype=np.float64)
    l_vec = l_vec / np.linalg.norm(l_vec)
    # Two-sided diffuse shading avoids dark flipped-normal artifacts
    diffuse = np.abs(n_hat @ l_vec)
    intensity = 0.34 + 0.66 * diffuse
    rgba = np.empty((tris.shape[0], 4), dtype=np.float64)
    rgba[:, 0] = np.clip(base_rgb[0] * intensity + 0.08 * (diffuse**4), 0.0, 1.0)
    rgba[:, 1] = np.clip(base_rgb[1] * intensity + 0.08 * (diffuse**4), 0.0, 1.0)
    rgba[:, 2] = np.clip(base_rgb[2] * intensity + 0.08 * (diffuse**4), 0.0, 1.0)
    rgba[:, 3] = 1.0
    return rgba


def _extract_exterior_boundary_quads(
    npz_data: dict[str, Any],
    field_key: str = "v_num",
) -> tuple[FloatArray, FloatArray]:
    """Extract exterior boundary quads ``(N_quad, 4, 3)`` and cell values ``(N_quad,)``."""
    coords = np.asarray(npz_data["coords"], dtype=np.float64)
    values = np.asarray(npz_data[field_key], dtype=np.float64)
    bmask = np.asarray(npz_data["boundary_mask"], dtype=np.bool_)
    block_shapes = np.asarray(npz_data["block_shapes"], dtype=np.int64)

    quad_list: list[FloatArray] = []
    val_list: list[FloatArray] = []

    offset = 0
    for shape in block_shapes:
        nx, ny, nz = int(shape[0]), int(shape[1]), int(shape[2])
        n_blk = nx * ny * nz
        sl = slice(offset, offset + n_blk)
        c_blk = coords[sl].reshape((nx, ny, nz, 3), order="C")
        v_blk = values[sl].reshape((nx, ny, nz), order="C")
        m_blk = bmask[sl].reshape((nx, ny, nz), order="C")
        offset += n_blk

        faces = (
            (c_blk[0, :, :, :], v_blk[0, :, :], m_blk[0, :, :]),
            (c_blk[-1, :, :, :], v_blk[-1, :, :], m_blk[-1, :, :]),
            (c_blk[:, 0, :, :], v_blk[:, 0, :], m_blk[:, 0, :]),
            (c_blk[:, -1, :, :], v_blk[:, -1, :], m_blk[:, -1, :]),
            (c_blk[:, :, 0, :], v_blk[:, :, 0], m_blk[:, :, 0]),
            (c_blk[:, :, -1, :], v_blk[:, :, -1], m_blk[:, :, -1]),
        )
        for fc, fv, fm in faces:
            if not np.all(fm):
                continue
            q = np.stack(
                [
                    fc[:-1, :-1, :],
                    fc[1:, :-1, :],
                    fc[1:, 1:, :],
                    fc[:-1, 1:, :],
                ],
                axis=2,
            ).reshape(-1, 4, 3)
            qv = 0.25 * (
                fv[:-1, :-1] + fv[1:, :-1] + fv[1:, 1:] + fv[:-1, 1:]
            ).ravel()
            quad_list.append(q)
            val_list.append(qv)

    if not quad_list:
        return np.empty((0, 4, 3), dtype=np.float64), np.empty(0, dtype=np.float64)
    return np.concatenate(quad_list, axis=0), np.concatenate(val_list, axis=0)


# ---------------------------------------------------------------------------
# Data Loading Helpers (Strictly from results/)
# ---------------------------------------------------------------------------


def _load_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        raise FileNotFoundError(f"Required results JSON not found: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def _load_npz(results_dir: Path, rel_npz: str) -> dict[str, Any]:
    path = results_dir / rel_npz
    if not path.is_file():
        raise FileNotFoundError(f"Required computed field snapshot not found: {path}")
    with np.load(path) as data:
        return {k: data[k] for k in data.files}


def _filter_primary_rows(
    summary_data: dict[str, Any],
    experiment_id: str,
) -> list[dict[str, Any]]:
    rows = [r for r in summary_data["rows"] if r["experiment_id"] == experiment_id]
    if not rows:
        raise ValueError(f"No rows found for experiment_id={experiment_id!r}")
    return sorted(rows, key=lambda r: int(r["degree_M"]))


def _save_figure(
    fig: Figure,
    figures_dir: Path,
    figure_id: str,
    formats: Sequence[str],
) -> list[str]:
    figures_dir.mkdir(parents=True, exist_ok=True)
    saved: list[str] = []
    for fmt in formats:
        ext = fmt.strip().lower().lstrip(".")
        if ext not in ("png", "pdf", "svg"):
            raise ValueError(f"Unsupported output format {fmt!r}")
        out_path = figures_dir / f"{figure_id}.{ext}"
        save_kwargs: dict[str, Any] = {"bbox_inches": "tight", "pad_inches": 0.12}
        if ext == "png":
            save_kwargs["dpi"] = 300
        fig.savefig(out_path, format=ext, **save_kwargs)
        saved.append(str(out_path))
    return saved


# ---------------------------------------------------------------------------
# Schematic Figures 1--4 (From Documented Definitions & Sec. 3.4 Equations)
# ---------------------------------------------------------------------------


def _draw_arrow_axes_2d(
    ax: Any,
    xlim: tuple[float, float],
    ylim: tuple[float, float],
    origin: tuple[float, float] = (0.0, 0.0),
    xlabel: str = r"$x$",
    ylabel: str = r"$y$",
) -> None:
    ox, oy = origin
    ax.annotate(
        "",
        xy=(xlim[1], oy),
        xytext=(xlim[0], oy),
        arrowprops={"arrowstyle": "-|>", "color": "black", "lw": 1.0, "mutation_scale": 11},
        zorder=2,
    )
    ax.annotate(
        "",
        xy=(ox, ylim[1]),
        xytext=(ox, ylim[0]),
        arrowprops={"arrowstyle": "-|>", "color": "black", "lw": 1.0, "mutation_scale": 11},
        zorder=2,
    )
    ax.text(xlim[1] + 0.03 * (xlim[1] - xlim[0]), oy, xlabel, va="center", ha="left", fontsize=11)
    ax.text(ox, ylim[1] + 0.03 * (ylim[1] - ylim[0]), ylabel, va="bottom", ha="center", fontsize=11)


def _render_fig01(fig: Figure) -> dict[str, Any]:
    # Left: 2D 8-node serendipity reference square [-1, 1]^2
    ax1 = fig.add_subplot(1, 2, 1)
    sq_x = [-1.0, 1.0, 1.0, -1.0, -1.0]
    sq_y = [-1.0, -1.0, 1.0, 1.0, -1.0]
    ax1.plot(sq_x, sq_y, color="black", lw=1.3, zorder=3)
    _draw_arrow_axes_2d(ax1, (-1.35, 1.48), (-1.35, 1.48), (0.0, 0.0), r"$\xi$", r"$\eta$")
    ax1.scatter(
        REFERENCE_SEEDS_2D[:, 0],
        REFERENCE_SEEDS_2D[:, 1],
        s=55,
        facecolor="white",
        edgecolor="black",
        linewidth=1.2,
        zorder=5,
    )
    offsets_2d = (
        (-0.14, -0.14),  # 1
        (0.14, -0.14),   # 2
        (0.14, 0.14),    # 3
        (-0.14, 0.14),   # 4
        (0.08, -0.16),   # 5
        (0.15, 0.10),    # 6
        (-0.10, 0.15),   # 7
        (-0.16, -0.10),  # 8
    )
    for idx, (x_pt, y_pt) in enumerate(REFERENCE_SEEDS_2D):
        dx, dy = offsets_2d[idx]
        ax1.text(x_pt + dx, y_pt + dy, str(idx + 1), ha="center", va="center", fontsize=10.5)
    ax1.set_xlim(-1.55, 1.72)
    ax1.set_ylim(-1.55, 1.72)
    ax1.set_aspect("equal")
    ax1.axis("off")

    # Right: 3D 20-node serendipity reference cube [-1, 1]^3 via oblique projection
    ax2 = fig.add_subplot(1, 2, 2)

    def _proj(pts: FloatArray) -> FloatArray:
        px = pts[:, 0] + 0.44 * pts[:, 1]
        py = pts[:, 2] + 0.40 * pts[:, 1]
        return np.column_stack([px, py])

    proj_seeds = _proj(REFERENCE_SEEDS_3D)
    # 12 cube edges (0-indexed); edges incident to hidden corner index 3 ((-1,1,-1)) are dashed
    edges_3d = (
        (0, 1), (1, 2), (2, 3), (3, 0),  # bottom
        (4, 5), (5, 6), (6, 7), (7, 4),  # top
        (0, 4), (1, 5), (2, 6), (3, 7),  # vertical
    )
    hidden_corners = {3}
    for u, v in edges_3d:
        is_hidden = (u in hidden_corners) or (v in hidden_corners)
        ax2.plot(
            [proj_seeds[u, 0], proj_seeds[v, 0]],
            [proj_seeds[u, 1], proj_seeds[v, 1]],
            color="black",
            lw=1.0 if is_hidden else 1.25,
            ls="--" if is_hidden else "-",
            zorder=2 if is_hidden else 3,
        )

    # Intrinsic axes from cube center (0, 0, 0)
    origin_2d = _proj(np.array([[0.0, 0.0, 0.0]]))[0]
    axis_tips = _proj(np.array([[1.48, 0.0, 0.0], [0.0, 1.48, 0.0], [0.0, 0.0, 1.48]]))
    axis_labels = (r"$\xi$", r"$\eta$", r"$\zeta$")
    label_offs = ((0.08, 0.0), (0.09, 0.07), (0.0, 0.08))
    for k in range(3):
        ax2.annotate(
            "",
            xy=tuple(axis_tips[k]),
            xytext=tuple(origin_2d),
            arrowprops={"arrowstyle": "-|>", "color": "black", "lw": 1.0, "mutation_scale": 11},
            zorder=4,
        )
        ax2.text(
            axis_tips[k, 0] + label_offs[k][0],
            axis_tips[k, 1] + label_offs[k][1],
            axis_labels[k],
            fontsize=11,
            ha="center",
            va="center",
        )

    ax2.scatter(
        proj_seeds[:, 0],
        proj_seeds[:, 1],
        s=50,
        facecolor="white",
        edgecolor="black",
        linewidth=1.15,
        zorder=6,
    )
    offsets_3d = (
        (-0.14, -0.10),  # 1
        (0.14, -0.10),   # 2
        (0.14, -0.05),   # 3
        (-0.12, 0.11),   # 4
        (-0.14, 0.05),   # 5
        (0.14, -0.11),   # 6
        (0.13, 0.09),    # 7
        (-0.14, 0.10),   # 8
        (0.0, -0.15),    # 9
        (0.15, -0.08),   # 10
        (0.0, -0.14),    # 11
        (-0.12, -0.08),  # 12
        (-0.15, 0.0),    # 13
        (0.15, 0.0),     # 14
        (0.15, 0.0),     # 15
        (-0.16, -0.03),  # 16
        (0.03, 0.14),    # 17
        (0.15, -0.06),   # 18
        (-0.04, 0.15),   # 19
        (-0.14, 0.08),   # 20
    )
    for idx, (px, py) in enumerate(proj_seeds):
        dx, dy = offsets_3d[idx]
        ax2.text(px + dx, py + dy, str(idx + 1), ha="center", va="center", fontsize=9.5, zorder=7)

    ax2.set_xlim(-1.85, 2.25)
    ax2.set_ylim(-1.85, 2.25)
    ax2.set_aspect("equal")
    ax2.axis("off")

    return {"min_val": None, "max_val": None, "n_nodes_2d": 8, "n_nodes_3d": 20}


def _render_fig02(fig: Figure) -> dict[str, Any]:
    purple = "#9A4D9A"

    # Left: Omega_1 trapezoid
    ax1 = fig.add_subplot(1, 2, 1)
    poly1 = np.array([[0.0, 0.0], [2.0, 0.0], [1.5, 2.0], [0.5, 2.0]])
    ax1.fill(poly1[:, 0], poly1[:, 1], facecolor=purple, edgecolor="black", lw=1.1, alpha=0.92, zorder=3)
    _draw_arrow_axes_2d(ax1, (-0.18, 2.32), (-0.18, 2.28), (0.0, 0.0), r"$x$", r"$y$")
    for t in (0.5, 1.0, 1.5, 2.0):
        ax1.plot([t, t], [-0.03, 0.03], color="black", lw=0.8, zorder=4)
        ax1.text(t, -0.07, f"{t:g}", ha="center", va="top", fontsize=8.5)
        ax1.plot([-0.03, 0.03], [t, t], color="black", lw=0.8, zorder=4)
        ax1.text(-0.06, t, f"{t:g}", ha="right", va="center", fontsize=8.5)
    ax1.text(1.0, 1.0, r"$\Omega_1$", ha="center", va="center", fontsize=12.5, fontweight="bold")
    ax1.text(1.0, 2.06, r"$y = 2$", ha="center", va="bottom", fontsize=9.5)
    ax1.text(1.0, 0.07, r"$y = 0$", ha="center", va="bottom", fontsize=9.5)
    ax1.text(0.45, 1.28, r"$x = \frac{y}{4}$", ha="left", va="center", fontsize=9.5)
    ax1.text(1.76, 1.28, r"$x = -\frac{y}{4} + 2$", ha="left", va="center", fontsize=9.5)
    ax1.set_xlim(-0.30, 2.55)
    ax1.set_ylim(-0.28, 2.42)
    ax1.set_aspect("equal")
    ax1.axis("off")

    # Right: Omega_2 curvilinear quad
    ax2 = fig.add_subplot(1, 2, 2)
    y_left = -25.0 + math.sqrt(674.0)
    y_right = -25.0 + math.sqrt(666.0)
    ys_l = np.linspace(-1.0, y_left, 150)
    xs_l = 1.0 + (ys_l ** 2) / 8.0
    ys_r = np.linspace(y_right, -1.0, 150)
    xs_r = 2.0 + (ys_r ** 2) / 8.0
    xs_top = np.linspace(xs_l[-1], xs_r[0], 60)
    ys_top = -4.0 * xs_top / 25.0 + 57.0 / 50.0
    px = np.concatenate([xs_l, xs_top, xs_r, [xs_l[0]]])
    py = np.concatenate([ys_l, ys_top, ys_r, [ys_l[0]]])

    ax2.fill(px, py, facecolor=purple, edgecolor="black", lw=1.1, alpha=0.92, zorder=3)
    # Draw coordinate axes at x=0.95 and y=-1.02 matching paper layout
    ax2.annotate(
        "",
        xy=(2.42, -1.0),
        xytext=(0.90, -1.0),
        arrowprops={"arrowstyle": "-|>", "color": "black", "lw": 0.95, "mutation_scale": 10},
        zorder=4,
    )
    ax2.annotate(
        "",
        xy=(0.96, 1.15),
        xytext=(0.96, -1.08),
        arrowprops={"arrowstyle": "-|>", "color": "black", "lw": 0.95, "mutation_scale": 10},
        zorder=4,
    )
    ax2.text(2.45, -1.0, r"$x$", va="center", ha="left", fontsize=10.5)
    ax2.text(0.96, 1.18, r"$y$", va="bottom", ha="center", fontsize=10.5)
    for tx in (1.0, 1.5, 2.0):
        ax2.plot([tx, tx], [-1.03, -0.97], color="black", lw=0.8, zorder=5)
        ax2.text(tx, -1.07, f"{tx:g}", ha="center", va="top", fontsize=8.5)
    for ty in (-1.0, -0.5, 0.0, 0.5, 1.0):
        ax2.plot([0.93, 0.99], [ty, ty], color="black", lw=0.8, zorder=5)
        ax2.text(0.91, ty, f"{ty:g}", ha="right", va="center", fontsize=8.5)

    ax2.text(1.52, 0.0, r"$\Omega_2$", ha="center", va="center", fontsize=12.5, fontweight="bold")
    ax2.text(1.62, -0.94, r"$y = -1$", ha="center", va="bottom", fontsize=9.5)
    ax2.text(1.70, 0.98, r"$y = -\frac{4x}{25} + \frac{57}{50}$", ha="center", va="bottom", fontsize=9.5)
    ax2.text(1.06, 0.62, r"$x = \frac{y^2}{8} + 1$", ha="left", va="center", fontsize=9.5)
    ax2.text(2.08, 0.55, r"$x = \frac{y^2}{8} + 2$", ha="left", va="center", fontsize=9.5)
    ax2.set_xlim(0.75, 2.72)
    ax2.set_ylim(-1.22, 1.32)
    ax2.set_aspect("equal")
    ax2.axis("off")

    return {"min_val": None, "max_val": None, "omega2_area": 1.8843197697}


def _render_fig03(fig: Figure) -> dict[str, Any]:
    purple = "#9A4D9A"

    # Left: Omega_3 L-shape
    ax1 = fig.add_subplot(1, 2, 1)
    poly3 = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.5, 1.0], [0.5, 0.5], [0.0, 0.5]])
    ax1.fill(poly3[:, 0], poly3[:, 1], facecolor=purple, edgecolor="black", lw=1.1, alpha=0.92, zorder=3)
    _draw_arrow_axes_2d(ax1, (-0.10, 1.18), (-0.10, 1.18), (0.0, 0.0), r"$x$", r"$y$")
    for t, lbl in ((0.5, r"$\frac{1}{2}$"), (1.0, r"$1$")):
        ax1.plot([t, t], [-0.02, 0.02], color="black", lw=0.8, zorder=4)
        ax1.text(t, -0.04, lbl, ha="center", va="top", fontsize=9.5)
        ax1.plot([-0.02, 0.02], [t, t], color="black", lw=0.8, zorder=4)
        ax1.text(-0.04, t, lbl, ha="right", va="center", fontsize=9.5)
    ax1.text(0.55, 0.25, r"$\Omega_3$", ha="center", va="center", fontsize=12.5, fontweight="bold")
    ax1.set_xlim(-0.18, 1.28)
    ax1.set_ylim(-0.18, 1.28)
    ax1.set_aspect("equal")
    ax1.axis("off")

    # Right: Omega_4 annular ring 1 <= x^2 + y^2 <= 2
    ax2 = fig.add_subplot(1, 2, 2)
    theta = np.linspace(0.0, 2.0 * math.pi, 361)
    r_out = math.sqrt(2.0)
    r_in = 1.0
    outer_verts = np.column_stack([r_out * np.cos(theta), r_out * np.sin(theta)])
    inner_verts = np.column_stack([r_in * np.cos(theta[::-1]), r_in * np.sin(theta[::-1])])
    verts = np.vstack([outer_verts, inner_verts])
    codes = (
        [MplPath.MOVETO]
        + [MplPath.LINETO] * (len(outer_verts) - 2)
        + [MplPath.CLOSEPOLY]
        + [MplPath.MOVETO]
        + [MplPath.LINETO] * (len(inner_verts) - 2)
        + [MplPath.CLOSEPOLY]
    )
    patch = PathPatch(MplPath(verts, codes), facecolor=purple, edgecolor="black", lw=1.1, alpha=0.92, zorder=3)
    ax2.add_patch(patch)
    _draw_arrow_axes_2d(ax2, (-1.85, 1.92), (-1.85, 1.92), (0.0, 0.0), r"$x$", r"$y$")
    ax2.text(0.95, -0.15, "1", ha="right", va="top", fontsize=9)
    ax2.text(r_out + 0.08, -0.12, r"$\sqrt{2}$", ha="left", va="top", fontsize=9.5)
    ax2.text(-0.12, 0.96, "1", ha="right", va="top", fontsize=9)
    ax2.text(-0.12, r_out + 0.08, r"$\sqrt{2}$", ha="right", va="bottom", fontsize=9.5)
    ax2.text(1.18, 0.30, r"$\Omega_4$", ha="center", va="center", fontsize=12.5, fontweight="bold")
    ax2.text(0.50, 0.20, r"$x^2+y^2=1$", ha="center", va="center", fontsize=8.8)
    ax2.text(1.15, 1.25, r"$x^2+y^2=2$", ha="left", va="bottom", fontsize=9.5)
    ax2.set_xlim(-2.0, 2.2)
    ax2.set_ylim(-2.0, 2.2)
    ax2.set_aspect("equal")
    ax2.axis("off")

    return {"min_val": None, "max_val": None}


def _render_fig04(fig: Figure) -> dict[str, Any]:
    purple = "#9A4D9A"
    light_purple = "#C99BC9"

    # Oblique 3D projection matching paper Fig. 4:
    # x -> right/up (+0.94, +0.20), y -> down-left (-0.65, -0.58), z -> up (0.0, +1.0)
    def _proj3(x: FloatArray, y: FloatArray, z: FloatArray) -> tuple[FloatArray, FloatArray]:
        return 0.94 * x - 0.62 * y, 0.16 * x - 0.56 * y + 1.0 * z

    def _draw_oblique_axes(ax: Any) -> None:
        o = (0.0, 0.0)
        tx = _proj3(np.array([1.28]), np.array([0.0]), np.array([0.0]))
        ty = _proj3(np.array([0.0]), np.array([1.28]), np.array([0.0]))
        tz = _proj3(np.array([0.0]), np.array([0.0]), np.array([1.28]))
        for tip, lbl, off in (
            ((float(tx[0][0]), float(tx[1][0])), r"$x$", (0.06, 0.0)),
            ((float(ty[0][0]), float(ty[1][0])), r"$y$", (-0.06, -0.04)),
            ((float(tz[0][0]), float(tz[1][0])), r"$z$", (0.0, 0.06)),
        ):
            ax.annotate(
                "",
                xy=tip,
                xytext=o,
                arrowprops={"arrowstyle": "-|>", "color": "black", "lw": 1.05, "mutation_scale": 11},
                zorder=4,
            )
            ax.text(tip[0] + off[0], tip[1] + off[1], lbl, ha="center", va="center", fontsize=11)
        for val in (0.5, 1.0):
            px, py = _proj3(np.array([val]), np.array([0.0]), np.array([0.0]))
            ax.text(float(px[0]), float(py[0]) - 0.07, f"{val:g}", ha="center", va="top", fontsize=8.5)
            qx, qy = _proj3(np.array([0.0]), np.array([val]), np.array([0.0]))
            ax.text(float(qx[0]) - 0.07, float(qy[0]) + 0.02, f"{val:g}", ha="right", va="center", fontsize=8.5)
            rx, ry = _proj3(np.array([0.0]), np.array([0.0]), np.array([val]))
            ax.text(float(rx[0]) - 0.06, float(ry[0]), f"{val:g}", ha="right", va="center", fontsize=8.5)

    # Left: Stated solid quarter-cylinder Omega_5 (0 <= r <= 1, x,y>=0, z in [0,1])
    ax1 = fig.add_subplot(1, 2, 1)
    th = np.linspace(0.0, 0.5 * math.pi, 90)
    cx = np.concatenate([[0.0], np.cos(th), [0.0]])
    cy = np.concatenate([[0.0], np.sin(th), [0.0]])
    bx, by = _proj3(cx, cy, np.zeros_like(cx))
    tx, ty = _proj3(cx, cy, np.ones_like(cx))
    ax1.fill(bx, by, facecolor=light_purple, edgecolor="#663366", lw=1.0, alpha=0.75, zorder=2)
    ax1.fill(tx, ty, facecolor=purple, edgecolor="#663366", lw=1.0, alpha=0.80, zorder=5)
    # Vertical rulings along the curved outer arc r=1
    for t_val in np.linspace(0.0, 0.5 * math.pi, 17):
        x0, y0 = _proj3(np.array([math.cos(t_val)]), np.array([math.sin(t_val)]), np.array([0.0]))
        x1, y1 = _proj3(np.array([math.cos(t_val)]), np.array([math.sin(t_val)]), np.array([1.0]))
        ax1.plot([float(x0[0]), float(x1[0])], [float(y0[0]), float(y1[0])], color="#444444", lw=0.6, zorder=3)
    # Front corner edge (x=0, y=1) and (x=1, y=0)
    for px0, py0 in ((1.0, 0.0), (0.0, 1.0)):
        u0, v0 = _proj3(np.array([px0]), np.array([py0]), np.array([0.0]))
        u1, v1 = _proj3(np.array([px0]), np.array([py0]), np.array([1.0]))
        ax1.plot([float(u0[0]), float(u1[0])], [float(v0[0]), float(v1[0])], color="black", lw=0.9, zorder=4)
    _draw_oblique_axes(ax1)
    lx, ly = _proj3(np.array([0.45]), np.array([0.35]), np.array([0.46]))
    ax1.text(float(lx[0]), float(ly[0]), r"$\Omega_5$", ha="center", va="center", fontsize=12.5, fontweight="bold", zorder=6)
    ax1.set_title(r"Stated Solid $\Omega_5: 0 \leq r \leq 1,\, z \in [0,1]$" + "\n(Note: contradicts Fig. 15 hollow plot)", fontsize=9.2)
    ax1.set_xlim(-1.05, 1.38)
    ax1.set_ylim(-0.92, 1.48)
    ax1.set_aspect("equal")
    ax1.axis("off")

    # Right: Sphere Omega_6 centered at (0.5, 0.5, 0.5), radius 0.5
    ax2 = fig.add_subplot(1, 2, 2)
    _draw_oblique_axes(ax2)
    ang = np.linspace(0.0, 2.0 * math.pi, 240)
    r_sph = 0.5
    # Equatorial disk at z = 0.5
    ex, ey = _proj3(0.5 + r_sph * np.cos(ang), 0.5 + r_sph * np.sin(ang), np.full_like(ang, 0.5))
    ax2.fill(ex, ey, facecolor=purple, edgecolor="#662266", lw=1.0, alpha=0.80, zorder=3)
    # Meridian x = 0.5 and meridian y = 0.5
    m1x, m1y = _proj3(np.full_like(ang, 0.5), 0.5 + r_sph * np.cos(ang), 0.5 + r_sph * np.sin(ang))
    m2x, m2y = _proj3(0.5 + r_sph * np.cos(ang), np.full_like(ang, 0.5), 0.5 + r_sph * np.sin(ang))
    ax2.plot(m1x, m1y, color="#7A377A", lw=1.0, ls="--", zorder=4)
    ax2.plot(m2x, m2y, color="#7A377A", lw=1.0, zorder=4)
    # Outer silhouette circle in projected coordinates around projected center
    c_px, c_py = _proj3(np.array([0.5]), np.array([0.5]), np.array([0.5]))
    sil_r = 0.54
    ax2.plot(
        float(c_px[0]) + sil_r * np.cos(ang),
        float(c_py[0]) + sil_r * np.sin(ang),
        color="#663366",
        lw=1.1,
        zorder=5,
    )
    ax2.text(float(c_px[0]), float(c_py[0]), r"$\Omega_6$", ha="center", va="center", fontsize=12.5, fontweight="bold", zorder=6)
    ax2.set_title(r"Sphere $\Omega_6$: center $(\frac{1}{2},\frac{1}{2},\frac{1}{2}),\, R=\frac{1}{2}$", fontsize=9.2)
    ax2.set_xlim(-1.05, 1.38)
    ax2.set_ylim(-0.92, 1.48)
    ax2.set_aspect("equal")
    ax2.axis("off")

    return {"min_val": None, "max_val": None}


# ---------------------------------------------------------------------------
# Computed Figures 5--16 + Companion Figures (Strictly from results/)
# ---------------------------------------------------------------------------


def _plot_loglog_error(
    ax: Any,
    m_vals: list[int],
    rms_vals: list[float],
    *,
    l2_lgl_vals: list[float] | None = None,
    blocked_norm_tag: bool = False,
    title: str = "Error Plot",
) -> tuple[float, float]:
    ax.loglog(m_vals, rms_vals, "g-o", lw=1.7, markersize=6, label="RMS error")
    all_y = list(rms_vals)
    if l2_lgl_vals is not None and any(v is not None for v in l2_lgl_vals):
        clean_l2 = [float(v) for v in l2_lgl_vals if v is not None]
        if len(clean_l2) == len(m_vals):
            ax.loglog(m_vals, clean_l2, "b--d", lw=1.4, markersize=5, label=r"$L^2_{\mathrm{LGL}}$ error")
            all_y.extend(clean_l2)

    # Reference O(M^-2) slope line anchored at first RMS point
    m_arr = np.asarray(m_vals, dtype=np.float64)
    ref_y = rms_vals[0] * (m_arr[0] / m_arr) ** 2
    ax.loglog(m_vals, ref_y, "k:", lw=1.1, alpha=0.75, label=r"$\mathcal{O}(M^{-2})$ ref.")

    ax.set_xticks(m_vals)
    ax.set_xticklabels([str(m) for m in m_vals])
    ax.minorticks_off()
    ax.set_xlabel(r"$M$ ($N = M$)")
    ax.set_ylabel("Discrete Error" + (" [BLOCKED 3D norm]" if blocked_norm_tag else r" ($L^2$ / RMS)"))
    ax.set_title(title)
    ax.grid(True, which="both", linestyle="--", alpha=0.35)
    ax.legend(loc="best", frameon=True)
    return float(min(all_y)), float(max(all_y))


def _plot_cpu_curve(
    ax: Any,
    m_vals: list[int],
    cpu_vals: list[float],
    color: str = "g",
    title: str = "CPU Time (Measured)",
) -> tuple[float, float]:
    ax.plot(m_vals, cpu_vals, f"{color}-s", lw=1.7, markersize=6, label="Measured wall time")
    ax.set_xticks(m_vals)
    ax.set_xlabel(r"$M$ ($N = M$)")
    ax.set_ylabel("CPU(s) [local hardware]")
    ax.set_title(title)
    ax.grid(True, axis="both", linestyle="--", alpha=0.35)
    ax.legend(loc="upper left", frameon=True)
    return float(min(cpu_vals)), float(max(cpu_vals))


def _plot_2d_blocks_field(
    fig: Figure,
    ax: Any,
    npz_data: dict[str, Any],
    field_key: str,
    *,
    cmap: str,
    title: str,
    cbar_label: str,
    draw_block_edges: bool = False,
) -> tuple[float, float]:
    coords = np.asarray(npz_data["coords"], dtype=np.float64)
    values = np.asarray(npz_data[field_key], dtype=np.float64)
    block_shapes = np.asarray(npz_data["block_shapes"], dtype=np.int64)

    vmin = float(np.min(values))
    vmax = float(np.max(values))
    norm = Normalize(vmin=vmin, vmax=vmax)

    offset = 0
    for shape in block_shapes:
        nx, ny = int(shape[0]), int(shape[1])
        n_blk = nx * ny
        sl = slice(offset, offset + n_blk)
        xb = coords[sl, 0].reshape((nx, ny), order="C")
        yb = coords[sl, 1].reshape((nx, ny), order="C")
        zb = values[sl].reshape((nx, ny), order="C")
        offset += n_blk
        ax.pcolormesh(xb, yb, zb, cmap=cmap, norm=norm, shading="gouraud", rasterized=True)
        if draw_block_edges and len(block_shapes) > 1:
            ax.plot(xb[0, :], yb[0, :], color="white", lw=0.45, alpha=0.55)
            ax.plot(xb[-1, :], yb[-1, :], color="white", lw=0.45, alpha=0.55)
            ax.plot(xb[:, 0], yb[:, 0], color="white", lw=0.45, alpha=0.55)
            ax.plot(xb[:, -1], yb[:, -1], color="white", lw=0.45, alpha=0.55)

    sm = ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    fig.colorbar(sm, ax=ax, fraction=0.046, pad=0.04, label=cbar_label)
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$y$")
    ax.set_title(title)
    ax.set_aspect("equal")
    return vmin, vmax


def _plot_3d_boundary_faces(
    fig: Figure,
    ax: Any,
    npz_data: dict[str, Any],
    *,
    title: str,
    cbar_label: str = r"$V^N$",
    elev: float = 24.0,
    azim: float = -48.0,
) -> tuple[float, float]:
    quads, qvals = _extract_exterior_boundary_quads(npz_data, field_key="v_num")
    v_all = np.asarray(npz_data["v_num"], dtype=np.float64)
    vmin = float(np.min(v_all))
    vmax = float(np.max(v_all))
    norm = Normalize(vmin=vmin, vmax=vmax)
    cmap_obj = matplotlib.colormaps["turbo"]
    rgba_quad = cmap_obj(norm(qvals))

    # Split each quad (0,1,2,3) into two triangles (0,1,2) and (0,2,3) for plot_trisurf
    if quads.shape[0] > 0:
        t1 = quads[:, [0, 1, 2], :]
        t2 = quads[:, [0, 2, 3], :]
        tris = np.empty((2 * quads.shape[0], 3, 3), dtype=np.float64)
        tris[0::2] = t1
        tris[1::2] = t2
        rgba_tri = np.repeat(rgba_quad, 2, axis=0)
        pts = tris.reshape(-1, 3)
        tri_idx = np.arange(pts.shape[0], dtype=np.int64).reshape(-1, 3)
        coll = ax.plot_trisurf(
            pts[:, 0],
            pts[:, 1],
            pts[:, 2],
            triangles=tri_idx,
            shade=False,
            linewidth=0.15,
            antialiased=True,
        )
        coll.set_facecolor(rgba_tri)
        coll.set_edgecolor(rgba_tri)

    coords = np.asarray(npz_data["coords"], dtype=np.float64)
    ax.set_xlim(float(np.min(coords[:, 0])), float(np.max(coords[:, 0])))
    ax.set_ylim(float(np.min(coords[:, 1])), float(np.max(coords[:, 1])))
    ax.set_zlim(float(np.min(coords[:, 2])), float(np.max(coords[:, 2])))
    ax.set_box_aspect(np.ptp(coords, axis=0))
    ax.view_init(elev=elev, azim=azim)
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$y$")
    ax.set_zlabel(r"$z$", labelpad=6)
    ax.set_title(title)

    sm = ScalarMappable(norm=norm, cmap="turbo")
    sm.set_array([])
    fig.colorbar(sm, ax=ax, fraction=0.045, pad=0.14, shrink=0.82, label=cbar_label)
    return vmin, vmax


def _plot_3d_isosurface(
    ax: Any,
    npz_data: dict[str, Any],
    isovalue: float,
    *,
    title: str,
    elev: float = 24.0,
    azim: float = -135.0,
) -> tuple[int, float, float]:
    tris = _extract_multiblock_isosurface(npz_data, level=isovalue)
    rgba = _shade_isosurface_triangles(tris)
    if tris.shape[0] > 0:
        pts = tris.reshape(-1, 3)
        tri_idx = np.arange(pts.shape[0], dtype=np.int64).reshape(-1, 3)
        coll = ax.plot_trisurf(
            pts[:, 0],
            pts[:, 1],
            pts[:, 2],
            triangles=tri_idx,
            shade=False,
            linewidth=0.0,
            antialiased=False,
        )
        coll.set_facecolor(rgba)
        coll.set_edgecolor("none")
        pad = 0.04 * np.maximum(np.ptp(pts, axis=0), 1e-3)
        ax.set_xlim(float(np.min(pts[:, 0]) - pad[0]), float(np.max(pts[:, 0]) + pad[0]))
        ax.set_ylim(float(np.min(pts[:, 1]) - pad[1]), float(np.max(pts[:, 1]) + pad[1]))
        ax.set_zlim(float(np.min(pts[:, 2]) - pad[2]), float(np.max(pts[:, 2]) + pad[2]))
        ax.set_box_aspect(np.ptp(pts, axis=0) + 2 * pad)
    else:
        coords = np.asarray(npz_data["coords"], dtype=np.float64)
        ax.set_xlim(float(np.min(coords[:, 0])), float(np.max(coords[:, 0])))
        ax.set_ylim(float(np.min(coords[:, 1])), float(np.max(coords[:, 1])))
        ax.set_zlim(float(np.min(coords[:, 2])), float(np.max(coords[:, 2])))

    ax.view_init(elev=elev, azim=azim)
    ax.set_xlabel(r"$x$")
    ax.set_ylabel(r"$y$")
    ax.set_zlabel(r"$z$")
    ax.set_title(title)
    v_all = np.asarray(npz_data["v_num"], dtype=np.float64)
    return int(tris.shape[0]), float(np.min(v_all)), float(np.max(v_all))


def _render_fig05(fig: Figure, results_dir: Path, summary: dict[str, Any]) -> dict[str, Any]:
    rows = _filter_primary_rows(summary, "T1_2D_T3_a05_b05")
    m_vals = [int(r["degree_M"]) for r in rows]
    rms_vals = [float(r["rms"]) for r in rows]
    npz = _load_npz(results_dir, "fields/T1_2D_T3_a05_b05_M32.npz")

    ax1 = fig.add_subplot(1, 2, 1)
    emin, emax = _plot_loglog_error(ax1, m_vals, rms_vals, title=r"Error Plot ($\alpha=\beta=0.5$, $[0,1]^2$)")

    ax2 = fig.add_subplot(1, 2, 2)
    fmin, fmax = _plot_2d_blocks_field(
        fig, ax2, npz, "abs_error", cmap="turbo",
        title="Absolute Error Distribution ($M = 32$)",
        cbar_label=r"$|v - V^N|$",
    )
    return {"error_min": emin, "error_max": emax, "field_min": fmin, "field_max": fmax}


def _render_fig06(fig: Figure, results_dir: Path, summary: dict[str, Any]) -> dict[str, Any]:
    rows = _filter_primary_rows(summary, "T1_2D_T3_a05_b05")
    m_vals = [int(r["degree_M"]) for r in rows]
    cpu_vals = [float(r["cpu_seconds"]) for r in rows]
    npz = _load_npz(results_dir, "fields/T1_2D_T3_a05_b05_M32.npz")

    ax1 = fig.add_subplot(1, 2, 1)
    cmin, cmax = _plot_cpu_curve(ax1, m_vals, cpu_vals, color="g", title=r"CPU Time ($\alpha=\beta=0.5$, $[0,1]^2$)")

    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    nx, ny = map(int, npz["block_shapes"][0])
    xb = npz["coords"][:, 0].reshape((nx, ny), order="C")
    yb = npz["coords"][:, 1].reshape((nx, ny), order="C")
    vb = npz["v_num"].reshape((nx, ny), order="C")
    vmin, vmax = float(np.min(vb)), float(np.max(vb))
    surf = ax2.plot_surface(xb, yb, vb, cmap="turbo", edgecolor="none", antialiased=True, rstride=1, cstride=1)
    ax2.view_init(elev=25.0, azim=-48.0)
    ax2.set_xlabel(r"$x$")
    ax2.set_ylabel(r"$y$")
    ax2.set_zlabel(r"$V^N(x,y,T)$", labelpad=6)
    ax2.set_title(r"Surface Plot of $V^N(x,y,T)$ ($M = 32$)")
    fig.colorbar(surf, ax=ax2, fraction=0.045, pad=0.14, shrink=0.82, label=r"$V^N$")
    return {"cpu_min": cmin, "cpu_max": cmax, "field_min": vmin, "field_max": vmax}


def _render_fig07(fig: Figure, results_dir: Path, summary: dict[str, Any]) -> dict[str, Any]:
    rows = _filter_primary_rows(summary, "T1_3D_T6_a06_b09")
    m_vals = [int(r["degree_M"]) for r in rows]
    rms_vals = [float(r["rms"]) for r in rows]
    l2_vals = [float(r["l2_lgl"]) for r in rows]
    npz = _load_npz(results_dir, "fields/T1_3D_T6_a06_b09_M20.npz")

    ax1 = fig.add_subplot(1, 2, 1)
    emin, emax = _plot_loglog_error(
        ax1, m_vals, rms_vals, l2_lgl_vals=l2_vals, blocked_norm_tag=True,
        title=r"Error Plot ($(\alpha,\beta)=(0.6,0.9)$, $[0,1]^3$)",
    )

    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    coords = np.asarray(npz["coords"], dtype=np.float64)
    v_num = np.asarray(npz["v_num"], dtype=np.float64)
    vmin, vmax = float(np.min(v_num)), float(np.max(v_num))
    sc = ax2.scatter(coords[:, 0], coords[:, 1], coords[:, 2], c=v_num, cmap="turbo", s=4.0, alpha=0.75)
    ax2.view_init(elev=24.0, azim=-48.0)
    ax2.set_xlabel(r"$x$")
    ax2.set_ylabel(r"$y$")
    ax2.set_zlabel(r"$z$", labelpad=6)
    ax2.set_title(r"Scatter Plot of $V^N$ ($M=20$; unstated in paper)")
    fig.colorbar(sc, ax=ax2, fraction=0.045, pad=0.14, shrink=0.82, label=r"$V^N$")
    return {"error_min": emin, "error_max": emax, "field_min": vmin, "field_max": vmax}


def _render_fig08(fig: Figure, results_dir: Path, summary: dict[str, Any]) -> dict[str, Any]:
    rows = _filter_primary_rows(summary, "T1_3D_T6_a06_b09")
    m_vals = [int(r["degree_M"]) for r in rows]
    cpu_vals = [float(r["cpu_seconds"]) for r in rows]
    npz = _load_npz(results_dir, "fields/T1_3D_T6_a06_b09_M20.npz")

    ax1 = fig.add_subplot(1, 2, 1)
    cmin, cmax = _plot_cpu_curve(ax1, m_vals, cpu_vals, color="b", title=r"CPU Time ($(\alpha,\beta)=(0.6,0.9)$, $[0,1]^3$)")

    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    fmin, fmax = _plot_3d_boundary_faces(
        fig, ax2, npz,
        title=r"Boundary Surface $V^N$ ($M=20$; unstated in paper)",
        elev=24.0, azim=-48.0,
    )
    return {"cpu_min": cmin, "cpu_max": cmax, "field_min": fmin, "field_max": fmax}


def _render_fig09(fig: Figure, results_dir: Path, summary: dict[str, Any]) -> dict[str, Any]:
    rows = _filter_primary_rows(summary, "T2_2D_T7_a03_b03")
    m_vals = [int(r["degree_M"]) for r in rows]
    rms_vals = [float(r["rms"]) for r in rows]
    npz = _load_npz(results_dir, "fields/T2_2D_T7_a03_b03_M40.npz")

    ax1 = fig.add_subplot(1, 2, 1)
    emin, emax = _plot_loglog_error(ax1, m_vals, rms_vals, title=r"Error Plot ($\alpha=\beta=0.3$, $[0,\pi]^2$)")

    ax2 = fig.add_subplot(1, 2, 2)
    fmin, fmax = _plot_2d_blocks_field(
        fig, ax2, npz, "v_num", cmap="turbo",
        title=r"Density of $V^N$ ($T=2, M = 40$)",
        cbar_label=r"$V^N$",
    )
    return {"error_min": emin, "error_max": emax, "field_min": fmin, "field_max": fmax}


def _render_fig10(fig: Figure, results_dir: Path, summary: dict[str, Any]) -> dict[str, Any]:
    rows = _filter_primary_rows(summary, "T2_3D_T8_a01_b03")
    m_vals = [int(r["degree_M"]) for r in rows]
    rms_vals = [float(r["rms"]) for r in rows]
    l2_vals = [float(r["l2_lgl"]) for r in rows]
    npz = _load_npz(results_dir, "fields/T2_3D_T8_a01_b03_M20.npz")

    ax1 = fig.add_subplot(1, 2, 1)
    emin, emax = _plot_loglog_error(
        ax1, m_vals, rms_vals, l2_lgl_vals=l2_vals, blocked_norm_tag=True,
        title=r"Error Plot ($(\alpha,\beta)=(0.1,0.3)$, $[0,\pi]^3$)",
    )

    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    fmin, fmax = _plot_3d_boundary_faces(
        fig, ax2, npz,
        title=r"Boundary Surface $V^N$ ($T=2, M=20$; unstated)",
        elev=24.0, azim=-48.0,
    )
    return {"error_min": emin, "error_max": emax, "field_min": fmin, "field_max": fmax}


def _render_2d_fbm_pair(
    fig: Figure,
    results_dir: Path,
    npz_rel: str,
    domain_label: str,
    ab_label: str,
) -> dict[str, Any]:
    npz = _load_npz(results_dir, npz_rel)
    m_deg = int(npz["degree"])
    ax1 = fig.add_subplot(1, 2, 1)
    emin, emax = _plot_2d_blocks_field(
        fig, ax1, npz, "abs_error", cmap="viridis",
        title=f"Absolute Error ($M={m_deg}$, {domain_label})",
        cbar_label=r"$|v - V^N|$",
        draw_block_edges=True,
    )
    ax2 = fig.add_subplot(1, 2, 2)
    fmin, fmax = _plot_2d_blocks_field(
        fig, ax2, npz, "v_num", cmap="turbo",
        title=f"Solution Density $V^N$ ($M={m_deg}$, {ab_label})",
        cbar_label=r"$V^N$",
        draw_block_edges=True,
    )
    return {"error_min": emin, "error_max": emax, "field_min": fmin, "field_max": fmax}


def _render_3d_fbm_pair(
    fig: Figure,
    results_dir: Path,
    npz_rel: str,
    isovalue: float,
    left_title: str,
    right_title: str,
    *,
    elev: float = 24.0,
    azim: float = -135.0,
    right_azim: float | None = None,
) -> dict[str, Any]:
    npz = _load_npz(results_dir, npz_rel)
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    n_tris, vmin, vmax = _plot_3d_isosurface(
        ax1, npz, isovalue, title=left_title, elev=elev, azim=azim
    )
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    bmin, bmax = _plot_3d_boundary_faces(
        fig, ax2, npz, title=right_title, elev=elev, azim=(azim if right_azim is None else right_azim)
    )
    return {
        "n_isosurface_triangles": n_tris,
        "isovalue": isovalue,
        "field_min": vmin,
        "field_max": vmax,
        "boundary_min": bmin,
        "boundary_max": bmax,
    }


# ---------------------------------------------------------------------------
# Supplementary Convergence & Diagnostic Figures (FigS1, FigS2, FigS3)
# ---------------------------------------------------------------------------


def _render_figs1(fig: Figure, results_dir: Path) -> dict[str, Any]:
    conv = _load_json(results_dir / "convergence_studies.json")
    t_rows = conv["temporal_rows"]
    grouped: dict[str, list[dict[str, Any]]] = {}
    for r in t_rows:
        grouped.setdefault(str(r["experiment_id"]), []).append(r)

    labels_map = {
        "conv_t_2d_rect_t1": r"2D Rect $[0,1]^2$ ($M=12$)",
        "conv_t_2d_rect_t2": r"2D Rect $[0,\pi]^2$ ($M=16$)",
        "conv_t_2d_nonrect_o3": r"2D $\Omega_3$ ($M=14$)",
        "conv_t_3d_rect_t1": r"3D Rect $[0,1]^3$ ($M=10$)",
        "conv_t_3d_nonrect_o5h": r"3D $\Omega_5$ hollow ($M=10$)",
    }

    ax1 = fig.add_subplot(1, 2, 1)
    ax2 = fig.add_subplot(1, 2, 2)
    markers = ("o", "s", "^", "D", "v")
    all_err: list[float] = []
    for idx, (exp_id, rows) in enumerate(grouped.items()):
        rows_s = sorted(rows, key=lambda r: float(r["tau"]), reverse=True)
        taus = [float(r["tau"]) for r in rows_s]
        errs = [float(r["rms"]) for r in rows_s]
        cos = [float(r["co_rms"]) if r["co_rms"] is not None else np.nan for r in rows_s]
        n_steps = [int(r["n_steps"]) for r in rows_s]
        all_err.extend(errs)
        lbl = labels_map.get(exp_id, exp_id)
        mk = markers[idx % len(markers)]
        ax1.loglog(taus, errs, marker=mk, lw=1.5, markersize=5, label=lbl)
        ax2.semilogx(n_steps[1:], cos[1:], marker=mk, lw=1.5, markersize=5, label=lbl)

    # O(tau^2) reference slope
    t_ref = np.array([0.25, 0.0125])
    ax1.loglog(t_ref, 0.06 * (t_ref ** 2), "k--", lw=1.1, label=r"$\mathcal{O}(\tau^2)$ ref.")
    ax1.invert_xaxis()
    ax1.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax1.set_xlabel(r"Time step $\tau$ (decreasing right)")
    ax1.set_ylabel("RMS error at $t = T$")
    ax1.set_title("Temporal-Only Refinement: Error vs. $\\tau$")
    ax1.grid(True, which="both", linestyle="--", alpha=0.35)
    ax1.legend(loc="best", fontsize=7.5)

    ax2.axhline(2.0, color="black", ls="--", lw=1.1, label="Theoretical order 2.0")
    ax2.set_xlabel(r"Time steps $N$")
    ax2.set_ylabel("Temporal Convergence Order (CO)")
    ax2.set_ylim(1.2, 2.4)
    ax2.set_title("Measured Temporal CO (Fixed High Spatial $M$)")
    ax2.grid(True, which="both", linestyle="--", alpha=0.35)
    ax2.legend(loc="best", fontsize=7.5)

    return {"min_val": float(min(all_err)), "max_val": float(max(all_err))}


def _render_figs2(fig: Figure, results_dir: Path) -> dict[str, Any]:
    conv = _load_json(results_dir / "convergence_studies.json")
    p_rows = conv["spatial_rows"]
    grouped: dict[str, list[dict[str, Any]]] = {}
    for r in p_rows:
        grouped.setdefault(str(r["experiment_id"]), []).append(r)

    labels_map = {
        "conv_p_2d_rect_t2": r"2D Rect $[0,\pi]^2$ ($\tau=0.005$)",
        "conv_p_2d_nonrect_o2": r"2D $\Omega_2$ ($\tau=0.005$)",
        "conv_p_3d_rect_t1": r"3D Rect $[0,1]^3$ ($\tau=0.005$)",
        "conv_p_3d_nonrect_o5h": r"3D $\Omega_5$ hollow ($\tau=0.0125$)",
        "conv_p_3d_nonrect_o6": r"3D $\Omega_6$ 1-block ($\tau=0.0125$)",
    }

    ax1 = fig.add_subplot(1, 2, 1)
    ax2 = fig.add_subplot(1, 2, 2)
    markers = ("o", "s", "^", "D", "v")
    all_err: list[float] = []
    for idx, (exp_id, rows) in enumerate(grouped.items()):
        rows_s = sorted(rows, key=lambda r: int(r["degree_M"]))
        ms = [int(r["degree_M"]) for r in rows_s]
        # Floor machine-zero M=2 rect point cleanly for visual legibility on log axis
        rms = [max(float(r["rms"]), 1e-12) for r in rows_s]
        l2s = [
            max(float(r["l2_lgl"] if r["l2_lgl"] is not None else r["rms"]), 1e-12)
            for r in rows_s
        ]
        all_err.extend([float(r["rms"]) for r in rows_s])
        lbl = labels_map.get(exp_id, exp_id)
        mk = markers[idx % len(markers)]
        ax1.semilogy(ms, rms, marker=mk, lw=1.5, markersize=5, label=lbl)
        ax2.semilogy(ms, l2s, marker=mk, lw=1.5, markersize=5, label=lbl)

    ax1.set_ylim(1e-7, 1.0)
    ax1.set_xlabel("Polynomial degree $M$")
    ax1.set_ylabel("RMS error at $t = T$")
    ax1.set_title(r"Spatial-Only $p$-Refinement (Fixed Small $\tau$)")
    ax1.grid(True, which="both", linestyle="--", alpha=0.35)
    ax1.legend(loc="best", fontsize=7.5)

    ax2.set_ylim(1e-7, 1.0)
    ax2.set_xlabel("Polynomial degree $M$")
    ax2.set_ylabel(r"$L^2_{\mathrm{LGL}}$ (or RMS) error")
    ax2.set_title(r"Spatial-Only Convergence ($L^2_{\mathrm{LGL}}$ Floor View)")
    ax2.grid(True, which="both", linestyle="--", alpha=0.35)
    ax2.legend(loc="best", fontsize=7.5)

    return {"min_val": float(min(all_err)), "max_val": float(max(all_err))}


def _render_figs3(fig: Figure, results_dir: Path) -> dict[str, Any]:
    diag = _load_json(results_dir / "diagnostics_summary.json")
    rows = diag["rows"]

    cases = (
        ("T2_2D_T7_a03_b03", 20, "Test 2 2D\n($M=20$)"),
        ("T2_3D_T8_a01_b03", 10, "Test 2 3D\n($M=10$)"),
        ("T3_2D_Omega1_T9_a04_b08", 16, r"$\Omega_1$" + "\n($M=16$)"),
        ("T3_2D_Omega3_T11_a05_b075", 16, r"$\Omega_3$" + "\n($M=16$)"),
        ("T4_3D_Omega5_T13_a02_b08", 10, r"$\Omega_5$ hollow" + "\n($M=10$)"),
        ("T4_3D_Omega6_T14_a05_b08", 10, r"$\Omega_6$ 1-blk" + "\n($M=10$)"),
    )
    conventions = ("forcing_lhs_phi", "forcing_rhs_phi_printed", "forcing_rhs_phi_consistent")
    conv_labels = (r"$\Phi$ on LHS + $f_{\mathrm{paper}}$", r"$\Phi$ on RHS + $f_{\mathrm{paper}}$ (printed)", r"$\Phi$ on RHS + $f_{\mathrm{cons}}$")
    colors = ("#1b9e77", "#d95f02", "#7570b3")

    lookup = {
        (r["experiment_id"], r["variant_id"], int(r["degree_M"])): r
        for r in rows
        if r["variant_id"] in conventions
    }

    x_idx = np.arange(len(cases), dtype=np.float64)
    width = 0.25

    ax1 = fig.add_subplot(1, 2, 1)
    all_rms: list[float] = []
    for c_i, (conv_id, lbl, col) in enumerate(zip(conventions, conv_labels, colors, strict=True)):
        vals = [float(lookup[(exp_id, conv_id, m_deg)]["rms"]) for exp_id, m_deg, _ in cases]
        all_rms.extend(vals)
        ax1.bar(x_idx + (c_i - 1) * width, vals, width=width, color=col, edgecolor="black", lw=0.5, label=lbl)
    ax1.set_yscale("log")
    ax1.set_xticks(x_idx)
    ax1.set_xticklabels([c[2] for c in cases], fontsize=8)
    ax1.set_ylabel("RMS error at $t = T$")
    ax1.set_title("Forcing Convention Comparison (DEV-01)")
    ax1.grid(True, axis="y", linestyle="--", alpha=0.35)
    ax1.legend(loc="upper right", fontsize=7.5)

    ax2 = fig.add_subplot(1, 2, 2)
    res_pr = [
        float(lookup[(exp_id, "forcing_rhs_phi_printed", m_deg)]["continuous_residual_rhs_printed_linf"])
        for exp_id, m_deg, _ in cases
    ]
    res_lhs = [
        max(float(lookup[(exp_id, "forcing_lhs_phi", m_deg)]["continuous_residual_lhs_linf"]), 1e-15)
        for exp_id, m_deg, _ in cases
    ]
    res_cons = [
        max(float(lookup[(exp_id, "forcing_rhs_phi_consistent", m_deg)]["continuous_residual_rhs_consistent_linf"]), 1e-15)
        for exp_id, m_deg, _ in cases
    ]
    ax2.bar(x_idx - 0.25, res_lhs, width=0.25, color="#1b9e77", edgecolor="black", lw=0.5, bottom=1e-17, label=r"LHS $\Phi$ residual ($\leq 10^{-15}$)")
    ax2.bar(x_idx, res_pr, width=0.25, color="#d95f02", edgecolor="black", lw=0.5, bottom=1e-17, label=r"Printed RHS $\Phi$ residual ($|-2\Phi(v)|$)")
    ax2.bar(x_idx + 0.25, res_cons, width=0.25, color="#7570b3", edgecolor="black", lw=0.5, bottom=1e-17, label=r"Consistent RHS $\Phi$ residual ($\leq 10^{-15}$)")
    ax2.set_yscale("log")
    ax2.set_ylim(1e-17, 1e4)
    ax2.set_xticks(x_idx)
    ax2.set_xticklabels([c[2] for c in cases], fontsize=8)
    ax2.set_ylabel(r"$\|\mathcal{R}_{\mathrm{cont}}\|_\infty$")
    ax2.set_title("Continuous Manufactured-Solution Residual")
    ax2.grid(True, axis="y", linestyle="--", alpha=0.35)
    ax2.legend(loc="upper right", fontsize=7.5)

    return {"min_val": float(min(all_rms)), "max_val": float(max(all_rms)), "max_rhs_printed_residual": float(max(res_pr))}


# ---------------------------------------------------------------------------
# Public Entry Points
# ---------------------------------------------------------------------------


def generate_figure(
    figure_id: str,
    results_dir: Path | str = "results",
    figures_dir: Path | str = "figures",
    formats: Sequence[str] = ("png", "pdf"),
) -> dict[str, Any]:
    """Render one configured figure from documented definitions or ``results/``."""
    if figure_id not in FIGURE_SPECS:
        raise KeyError(
            f"Unknown figure_id {figure_id!r}; expected one of {sorted(FIGURE_SPECS)}"
        )

    res_dir = Path(results_dir)
    fig_dir = Path(figures_dir)
    spec = dict(FIGURE_SPECS[figure_id])

    with plt.rc_context(_PUB_RC_PARAMS):
        fig = plt.figure(figsize=(11.6, 4.9))
        try:
            if figure_id == "Fig01":
                stats = _render_fig01(fig)
            elif figure_id == "Fig02":
                stats = _render_fig02(fig)
            elif figure_id == "Fig03":
                stats = _render_fig03(fig)
            elif figure_id == "Fig04":
                stats = _render_fig04(fig)
            elif figure_id == "Fig05":
                summary = _load_json(res_dir / "paper_tables_summary.json")
                stats = _render_fig05(fig, res_dir, summary)
            elif figure_id == "Fig06":
                summary = _load_json(res_dir / "paper_tables_summary.json")
                stats = _render_fig06(fig, res_dir, summary)
            elif figure_id == "Fig07":
                summary = _load_json(res_dir / "paper_tables_summary.json")
                stats = _render_fig07(fig, res_dir, summary)
            elif figure_id == "Fig08":
                summary = _load_json(res_dir / "paper_tables_summary.json")
                stats = _render_fig08(fig, res_dir, summary)
            elif figure_id == "Fig09":
                summary = _load_json(res_dir / "paper_tables_summary.json")
                stats = _render_fig09(fig, res_dir, summary)
            elif figure_id == "Fig10":
                summary = _load_json(res_dir / "paper_tables_summary.json")
                stats = _render_fig10(fig, res_dir, summary)
            elif figure_id == "Fig11":
                stats = _render_2d_fbm_pair(
                    fig, res_dir,
                    "fields/T3_2D_Omega1_default_reconstructed_a04_b08_M32.npz",
                    r"$\Omega_1$ 4-block [reconstructed]", r"$(\alpha,\beta)=(0.4,0.8)$",
                )
            elif figure_id == "Fig12":
                stats = _render_2d_fbm_pair(
                    fig, res_dir,
                    "fields/T3_2D_Omega2_default_reconstructed_a05_b05_M32.npz",
                    r"$\Omega_2$ 2-block [reconstructed]", r"$(\alpha,\beta)=(0.5,0.5)$",
                )
            elif figure_id == "Fig13":
                stats = _render_2d_fbm_pair(
                    fig, res_dir,
                    "fields/T3_2D_Omega3_default_reconstructed_a025_b075_M32.npz",
                    r"$\Omega_3$ 3-block [reconstructed]", r"$(\alpha,\beta)=(0.25,0.75)$",
                )
            elif figure_id == "Fig14":
                stats = _render_2d_fbm_pair(
                    fig, res_dir,
                    "fields/T3_2D_Omega4_8_block_octant_a05_b025_M32.npz",
                    r"$\Omega_4$ 8-block [reconstructed]", r"$(\alpha,\beta)=(0.5,0.25)$",
                )
            elif figure_id == "Fig15":
                stats = _render_3d_fbm_pair(
                    fig, res_dir,
                    "fields/T4_3D_omega5_hollow_fig15_inferred_a02_b08_M20.npz",
                    float(spec["isovalue"]),
                    left_title=r"Isosurface $V^N = 9.245\times 10^{-2}$ ($\Omega_5$ hollow inferred, $M=20$)",
                    right_title=r"Boundary Surface $V^N$ ($\Omega_5$ hollow, $M=20$)",
                    elev=24.0, azim=-135.0, right_azim=42.0,
                )
            elif figure_id == "Fig15b_omega5_solid_stated":
                stats = _render_3d_fbm_pair(
                    fig, res_dir,
                    "fields/T4_3D_omega5_solid_stated_a02_b08_M20.npz",
                    float(spec["isovalue"]),
                    left_title=r"Isosurface $V^N = 9.245\times 10^{-2}$ ($\Omega_5$ stated solid, $M=20$)",
                    right_title=r"Boundary Surface $V^N \geq 0$ ($\Omega_5$ stated solid, $M=20$)",
                    elev=24.0, azim=-135.0, right_azim=42.0,
                )
            elif figure_id == "Fig16":
                stats = _render_3d_fbm_pair(
                    fig, res_dir,
                    "fields/T4_3D_omega6_single_block_inferred_a05_b08_M20.npz",
                    float(spec["isovalue"]),
                    left_title=r"Isosurface $V^N = 7.879\times 10^{-1}$ ($\Omega_6$ 1-block inferred, $M=20$)",
                    right_title=r"Boundary Surface $V^N$ ($\Omega_6$ 1-block, $M=20$)",
                    elev=24.0, azim=-135.0,
                )
            elif figure_id == "Fig16b_omega6_7block_M10":
                stats = _render_3d_fbm_pair(
                    fig, res_dir,
                    "fields/T4_3D_omega6_7block_cubed_sphere_a05_b08_M10.npz",
                    float(spec["isovalue"]),
                    left_title=r"Isosurface $V^N = 7.879\times 10^{-1}$ ($\Omega_6$ 7-block cubed-sphere, $M=10$)",
                    right_title=r"Boundary Surface $V^N$ ($\Omega_6$ 7-block, $M=10$)",
                    elev=24.0, azim=-135.0,
                )
            elif figure_id == "FigS1_temporal_convergence":
                stats = _render_figs1(fig, res_dir)
            elif figure_id == "FigS2_spatial_convergence":
                stats = _render_figs2(fig, res_dir)
            elif figure_id == "FigS3_forcing_diagnostics":
                stats = _render_figs3(fig, res_dir)
            else:  # pragma: no cover
                raise KeyError(figure_id)

            # Subtle governance footer for computed/reconstructed figures
            if spec["category"] not in ("schematic",):
                prov = spec["provenance"]
                tbl = spec.get("table_ref", "N/A")
                fig.suptitle(
                    f"{spec['paper_fig']} | {tbl} | Provenance: {prov}",
                    fontsize=9.5,
                    y=0.995,
                    color="#333333",
                )
            fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.955))
            output_paths = _save_figure(fig, fig_dir, figure_id, formats)
        finally:
            plt.close(fig)

    source_files = list(spec.get("source_files", []))
    if "field_npz" in spec:
        source_files.append(str(spec["field_npz"]))
    if spec.get("experiment_id") is not None and "paper_tables_summary.json" not in source_files:
        source_files.insert(0, "paper_tables_summary.json")

    return {
        "figure_id": figure_id,
        "paper_fig": spec["paper_fig"],
        "category": spec["category"],
        "table_ref": spec.get("table_ref"),
        "experiment_id": spec.get("experiment_id"),
        "domain": spec.get("domain"),
        "alpha": spec.get("alpha"),
        "beta": spec.get("beta"),
        "resolution_M": spec.get("resolution_M"),
        "provenance": spec["provenance"],
        "note": spec.get("note", ""),
        "source_files": source_files,
        "output_paths": output_paths,
        "plotted_stats": stats,
    }


def generate_all_figures(
    results_dir: Path | str = "results",
    figures_dir: Path | str = "figures",
    formats: Sequence[str] = ("png", "pdf"),
    only: Sequence[str] | None = None,
    include_supplementary: bool = True,
    include_companions: bool = True,
    logger: logging.Logger | None = None,
) -> dict[str, Any]:
    """Generate all configured figures and write ``figures_manifest_report.json``."""
    res_dir = Path(results_dir)
    fig_dir = Path(figures_dir)
    fig_dir.mkdir(parents=True, exist_ok=True)

    if only:
        target_ids = [item.strip() for item in only if item.strip()]
    else:
        target_ids = []
        for fig_id, spec in FIGURE_SPECS.items():
            cat = spec["category"]
            if cat == "supplementary" and not include_supplementary:
                continue
            if cat == "companion_3d_fbm" and not include_companions:
                continue
            target_ids.append(fig_id)

    entries: list[dict[str, Any]] = []
    for fig_id in target_ids:
        if logger is not None:
            logger.info("Generating %s (%s)...", fig_id, FIGURE_SPECS[fig_id]["paper_fig"])
        entry = generate_figure(
            fig_id,
            results_dir=res_dir,
            figures_dir=fig_dir,
            formats=formats,
        )
        entries.append(entry)
        if logger is not None:
            logger.info("  Saved %s -> %s", fig_id, ", ".join(entry["output_paths"]))

    manifest_report = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "results_dir": str(res_dir),
        "figures_dir": str(fig_dir),
        "formats": list(formats),
        "n_figures": len(entries),
        "figures": entries,
    }
    report_path = fig_dir / "figures_manifest_report.json"
    report_path.write_text(json.dumps(manifest_report, indent=2), encoding="utf-8")
    if logger is not None:
        logger.info("Wrote figure manifest report: %s", report_path)
    return manifest_report


__all__ = [
    "FIGURE_SPECS",
    "generate_all_figures",
    "generate_figure",
    "marching_tetrahedra_isosurface",
]
