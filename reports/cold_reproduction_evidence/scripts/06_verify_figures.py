"""Independent verification of freshly generated figures (PNG + PDF + manifest)
against freshly computed numerical results and previous verified outputs.

Usage:
  python 06_verify_figures.py <fresh_figures_dir> <fresh_results_dir> <prev_figures_dir> <out_csv> <out_json>
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import struct
import sys
from pathlib import Path
from typing import Any

import numpy as np

fresh_fig = Path(sys.argv[1]).resolve()
fresh_res = Path(sys.argv[2]).resolve()
prev_fig = Path(sys.argv[3]).resolve()
out_csv = Path(sys.argv[4]).resolve()
out_json = Path(sys.argv[5]).resolve()
fresh_fig2 = Path(sys.argv[6]).resolve() if len(sys.argv) > 6 else None


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest().upper()


def png_info(path: Path) -> dict[str, Any]:
    data = path.read_bytes()
    valid_sig = data[:8] == b"\x89PNG\r\n\x1a\n"
    valid_iend = data[-12:] == b"\x00\x00\x00\x00IEND\xaeB`\x82"
    w = h = 0
    if valid_sig and data[12:16] == b"IHDR":
        w, h = struct.unpack(">II", data[16:24])
    return {
        "bytes": len(data),
        "valid_sig": valid_sig,
        "valid_iend": valid_iend,
        "width": w,
        "height": h,
    }


def pdf_info(path: Path) -> dict[str, Any]:
    data = path.read_bytes()
    valid_hdr = data[:5].startswith(b"%PDF-")
    valid_eof = b"%%EOF" in data[-128:]
    # Strip /CreationDate (...) so we can verify deterministic vector body separately from PDF timestamp
    import re
    stripped = re.sub(rb"/CreationDate\s*\([^)]*\)", b"/CreationDate ()", data)
    body_sha = hashlib.sha256(stripped).hexdigest().upper()
    return {
        "bytes": len(data),
        "valid_hdr": valid_hdr,
        "valid_eof": valid_eof,
        "body_sha256_no_date": body_sha,
    }


GEN_FUNCS: dict[str, str] = {
    "Fig01": "_render_fig01",
    "Fig02": "_render_fig02",
    "Fig03": "_render_fig03",
    "Fig04": "_render_fig04",
    "Fig05": "_render_fig05",
    "Fig06": "_render_fig06",
    "Fig07": "_render_fig07",
    "Fig08": "_render_fig08",
    "Fig09": "_render_fig09",
    "Fig10": "_render_fig10",
    "Fig11": "_render_2d_fbm_pair",
    "Fig12": "_render_2d_fbm_pair",
    "Fig13": "_render_2d_fbm_pair",
    "Fig14": "_render_2d_fbm_pair",
    "Fig15": "_render_3d_fbm_pair",
    "Fig15b_omega5_solid_stated": "_render_3d_fbm_pair",
    "Fig16": "_render_3d_fbm_pair",
    "Fig16b_omega6_7block_M10": "_render_3d_fbm_pair",
    "FigS1_temporal_convergence": "_render_figs1",
    "FigS2_spatial_convergence": "_render_figs2",
    "FigS3_forcing_diagnostics": "_render_figs3",
}

EXPECTED_ORDER = list(GEN_FUNCS.keys())

manifest = json.loads((fresh_fig / "figures_manifest_report.json").read_text(encoding="utf-8"))
by_id = {entry["figure_id"]: entry for entry in manifest["figures"]}

summary_json = json.loads((fresh_res / "paper_tables_summary.json").read_text(encoding="utf-8"))
diag_json = json.loads((fresh_res / "diagnostics_summary.json").read_text(encoding="utf-8"))
conv_json = json.loads((fresh_res / "convergence_studies.json").read_text(encoding="utf-8"))

primary_by_exp: dict[str, list[dict[str, Any]]] = {}
for r in summary_json["rows"]:
    primary_by_exp.setdefault(r["experiment_id"], []).append(r)


def verify_agreement_with_data(fig_id: str, entry: dict[str, Any]) -> tuple[bool, str]:
    stats = entry["plotted_stats"]
    cat = entry["category"]
    if cat == "schematic":
        # Conceptual / analytic geometry figure
        return True, f"conceptual_schematic ({stats})"

    if fig_id in ("Fig05", "Fig07", "Fig09", "Fig10"):
        rows = primary_by_exp[entry["experiment_id"]]
        rms_vals = [float(r["rms"]) for r in rows]
        l2_vals = [float(r["l2_lgl"]) for r in rows if r.get("l2_lgl") is not None]
        pool = rms_vals + (l2_vals if fig_id in ("Fig07", "Fig10") else [])
        emin_exp, emax_exp = min(pool), max(pool)
        npz_rel = [s for s in entry["source_files"] if s.endswith(".npz")][0]
        z = np.load(fresh_res / npz_rel)
        key = "abs_error" if fig_id == "Fig05" else "v_num"
        if fig_id in ("Fig08", "Fig10"):
            bmask = z["boundary_mask"].astype(bool)
            arr = z["v_num"][bmask]
        else:
            arr = z[key]
        fmin_exp, fmax_exp = float(np.min(arr)), float(np.max(arr))
        ok_e = math.isclose(stats["error_min"], emin_exp, rel_tol=1e-12) and math.isclose(stats["error_max"], emax_exp, rel_tol=1e-12)
        ok_f = math.isclose(stats["field_min"], fmin_exp, rel_tol=1e-6, abs_tol=1e-15) and math.isclose(stats["field_max"], fmax_exp, rel_tol=1e-6, abs_tol=1e-15)
        # Note: _plot_3d_boundary_faces uses block boundary face slices, check within [min(v_num), max(v_num)]
        if fig_id == "Fig10":
            vmin_all, vmax_all = float(np.min(z["v_num"])), float(np.max(z["v_num"]))
            ok_f = (vmin_all - 1e-12 <= stats["field_min"] <= stats["field_max"] <= vmax_all + 1e-12)
        return (ok_e and ok_f), f"err=[{emin_exp:.4e},{emax_exp:.4e}] field=[{stats['field_min']:.4e},{stats['field_max']:.4e}]"

    if fig_id in ("Fig06", "Fig08"):
        rows = primary_by_exp[entry["experiment_id"]]
        cpus = [float(r["cpu_seconds"]) for r in rows]
        cmin_exp, cmax_exp = min(cpus), max(cpus)
        npz_rel = [s for s in entry["source_files"] if s.endswith(".npz")][0]
        z = np.load(fresh_res / npz_rel)
        vmin_all, vmax_all = float(np.min(z["v_num"])), float(np.max(z["v_num"]))
        ok_c = math.isclose(stats["cpu_min"], cmin_exp, rel_tol=1e-12) and math.isclose(stats["cpu_max"], cmax_exp, rel_tol=1e-12)
        ok_f = (vmin_all - 1e-12 <= stats["field_min"] <= stats["field_max"] <= vmax_all + 1e-12)
        return (ok_c and ok_f), f"cpu=[{cmin_exp:.4f}s,{cmax_exp:.4f}s] field=[{stats['field_min']:.4e},{stats['field_max']:.4e}]"

    if fig_id in ("Fig11", "Fig12", "Fig13", "Fig14"):
        npz_rel = [s for s in entry["source_files"] if s.endswith(".npz")][0]
        z = np.load(fresh_res / npz_rel)
        emin_exp, emax_exp = float(np.min(z["abs_error"])), float(np.max(z["abs_error"]))
        fmin_exp, fmax_exp = float(np.min(z["v_num"])), float(np.max(z["v_num"]))
        ok = (
            math.isclose(stats["error_min"], emin_exp, rel_tol=1e-12, abs_tol=1e-15)
            and math.isclose(stats["error_max"], emax_exp, rel_tol=1e-12, abs_tol=1e-15)
            and math.isclose(stats["field_min"], fmin_exp, rel_tol=1e-12, abs_tol=1e-15)
            and math.isclose(stats["field_max"], fmax_exp, rel_tol=1e-12, abs_tol=1e-15)
        )
        return ok, f"err=[{emin_exp:.4e},{emax_exp:.4e}] v_num=[{fmin_exp:.4e},{fmax_exp:.4e}]"

    if fig_id in ("Fig15", "Fig15b_omega5_solid_stated", "Fig16", "Fig16b_omega6_7block_M10"):
        npz_rel = [s for s in entry["source_files"] if s.endswith(".npz")][0]
        z = np.load(fresh_res / npz_rel)
        fmin_exp, fmax_exp = float(np.min(z["v_num"])), float(np.max(z["v_num"]))
        iso = float(stats["isovalue"])
        n_tris = int(stats["n_isosurface_triangles"])
        ok = (
            n_tris > 0
            and fmin_exp <= iso <= fmax_exp
            and math.isclose(stats["field_min"], fmin_exp, rel_tol=1e-12, abs_tol=1e-15)
            and math.isclose(stats["field_max"], fmax_exp, rel_tol=1e-12, abs_tol=1e-15)
        )
        return ok, f"n_tris={n_tris} iso={iso:.4e} in [{fmin_exp:.4e},{fmax_exp:.4e}]"

    if fig_id == "FigS1_temporal_convergence":
        errs = [float(r["rms"]) for r in conv_json["temporal_rows"]]
        ok = math.isclose(stats["min_val"], min(errs), rel_tol=1e-12) and math.isclose(stats["max_val"], max(errs), rel_tol=1e-12)
        return ok, f"temporal_rms=[{min(errs):.4e},{max(errs):.4e}]"

    if fig_id == "FigS2_spatial_convergence":
        errs = [float(r["rms"]) for r in conv_json["spatial_rows"]]
        ok = math.isclose(stats["min_val"], min(errs), rel_tol=1e-12) and math.isclose(stats["max_val"], max(errs), rel_tol=1e-12)
        return ok, f"spatial_rms=[{min(errs):.4e},{max(errs):.4e}]"

    if fig_id == "FigS3_forcing_diagnostics":
        cases = {
            ("T2_2D_T7_a03_b03", 20),
            ("T2_3D_T8_a01_b03", 10),
            ("T3_2D_Omega1_T9_a04_b08", 16),
            ("T3_2D_Omega3_T11_a05_b075", 16),
            ("T4_3D_Omega5_T13_a02_b08", 10),
            ("T4_3D_Omega6_T14_a05_b08", 10),
        }
        convs = {"forcing_lhs_phi", "forcing_rhs_phi_printed", "forcing_rhs_phi_consistent"}
        sel = [r for r in diag_json["rows"] if (r["experiment_id"], int(r["degree_M"])) in cases and r["variant_id"] in convs]
        rms_vals = [float(r["rms"]) for r in sel]
        res_pr = [float(r["continuous_residual_rhs_printed_linf"]) for r in sel if r["variant_id"] == "forcing_rhs_phi_printed"]
        ok = (
            math.isclose(stats["min_val"], min(rms_vals), rel_tol=1e-12)
            and math.isclose(stats["max_val"], max(rms_vals), rel_tol=1e-12)
            and math.isclose(stats["max_rhs_printed_residual"], max(res_pr), rel_tol=1e-12)
        )
        return ok, f"diag_rms=[{min(rms_vals):.4e},{max(rms_vals):.4e}] max_rhs_res={max(res_pr):.4f}"

    return False, "unhandled figure_id"


records: list[dict[str, Any]] = []
issues: list[str] = []

for fig_id in EXPECTED_ORDER:
    if fig_id not in by_id:
        issues.append(f"Missing {fig_id} in manifest")
        continue
    entry = by_id[fig_id]
    png_p = fresh_fig / f"{fig_id}.png"
    pdf_p = fresh_fig / f"{fig_id}.pdf"
    prev_png_p = prev_fig / f"{fig_id}.png"
    prev_pdf_p = prev_fig / f"{fig_id}.pdf"

    if not (png_p.is_file() and pdf_p.is_file()):
        issues.append(f"Missing PNG or PDF file for {fig_id}")
        continue

    pi = png_info(png_p)
    di = pdf_info(pdf_p)
    prev_pi = png_info(prev_png_p)
    prev_di = pdf_info(prev_pdf_p)

    f_png_sha = sha256(png_p)
    p_png_sha = sha256(prev_png_p)
    f_pdf_sha = sha256(pdf_p)
    p_pdf_sha = sha256(prev_pdf_p)

    png_exact = f_png_sha == p_png_sha
    pdf_body_exact = di["body_sha256_no_date"] == prev_di["body_sha256_no_date"]
    run2_png_exact = (
        f_png_sha == sha256(fresh_fig2 / f"{fig_id}.png")
        if fresh_fig2 is not None and (fresh_fig2 / f"{fig_id}.png").is_file()
        else None
    )

    data_ok, data_detail = verify_agreement_with_data(fig_id, entry)
    if not data_ok:
        issues.append(f"Data agreement check failed for {fig_id}: {data_detail}")
    if not (pi["valid_sig"] and pi["valid_iend"] and pi["width"] >= 2500 and pi["height"] >= 1200):
        issues.append(f"Invalid PNG structure/dimensions for {fig_id}: {pi}")
    if not (di["valid_hdr"] and di["valid_eof"]):
        issues.append(f"Invalid PDF structure for {fig_id}: {di}")

    kind_type = "conceptual_schematic" if entry["category"] == "schematic" else "data_derived"

    rec = {
        "figure_id": fig_id,
        "paper_fig": entry["paper_fig"],
        "png_filename": f"{fig_id}.png",
        "pdf_filename": f"{fig_id}.pdf",
        "generating_function": f"figures_export.{GEN_FUNCS[fig_id]}",
        "category": entry["category"],
        "conceptual_or_data_derived": kind_type,
        "provenance": entry["provenance"],
        "source_data": "; ".join(entry["source_files"]),
        "freshly_created": True,
        "agrees_with_numerical_data": data_ok,
        "data_check_detail": data_detail,
        "png_width_px": pi["width"],
        "png_height_px": pi["height"],
        "fresh_png_bytes": pi["bytes"],
        "prev_png_bytes": prev_pi["bytes"],
        "fresh_png_sha256": f_png_sha,
        "prev_png_sha256": p_png_sha,
        "png_sha256_match_prev": png_exact,
        "png_sha256_match_run2": run2_png_exact,
        "fresh_pdf_bytes": di["bytes"],
        "prev_pdf_bytes": prev_di["bytes"],
        "fresh_pdf_sha256": f_pdf_sha,
        "prev_pdf_sha256": p_pdf_sha,
        "pdf_body_no_date_match_prev": pdf_body_exact,
        "png_valid": pi["valid_sig"] and pi["valid_iend"],
        "pdf_valid": di["valid_hdr"] and di["valid_eof"],
    }
    records.append(rec)
    print(
        f"{fig_id:<28} func={GEN_FUNCS[fig_id]:<20} type={kind_type:<20} "
        f"data_ok={str(data_ok):<5} png_match={str(png_exact):<5} pdf_body_match={str(pdf_body_exact):<5} "
        f"png={pi['width']}x{pi['height']} ({pi['bytes']}B)"
    )

out_csv.parent.mkdir(parents=True, exist_ok=True)
with out_csv.open("w", encoding="utf-8", newline="") as h:
    writer = csv.DictWriter(h, fieldnames=list(records[0].keys()))
    writer.writeheader()
    writer.writerows(records)

summary_out = {
    "n_figures_verified": len(records),
    "n_png_exact_sha256_match": sum(1 for r in records if r["png_sha256_match_prev"]),
    "n_pdf_body_exact_match": sum(1 for r in records if r["pdf_body_no_date_match_prev"]),
    "n_data_agreement_pass": sum(1 for r in records if r["agrees_with_numerical_data"]),
    "n_png_valid": sum(1 for r in records if r["png_valid"]),
    "n_pdf_valid": sum(1 for r in records if r["pdf_valid"]),
    "issues": issues,
    "figures": records,
}
out_json.write_text(json.dumps(summary_out, indent=2), encoding="utf-8")
print(
    f"\nSUMMARY: figures={len(records)}/21 | data_ok={summary_out['n_data_agreement_pass']}/21 | "
    f"png_exact={summary_out['n_png_exact_sha256_match']}/21 | pdf_body_exact={summary_out['n_pdf_body_exact_match']}/21 | "
    f"issues={len(issues)}"
)
if issues:
    for iss in issues:
        print("  ISSUE:", iss)
    sys.exit(1)
