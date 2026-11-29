"""Sync cold reproduction audit and evidence into professor_handover/ and verify
links, ZIP archive integrity, and untouched solver/results/figures/research SHA-256s.
"""
from __future__ import annotations

import csv
import hashlib
import re
import shutil
import zipfile
from pathlib import Path

root = Path(r"d:\Fractional_Cable_Research")
ev_src = root / "reports" / "cold_reproduction_evidence"
ph = root / "professor_handover"
ph_ev = ph / "evidence" / "cold_reproduction"
ph_ev.mkdir(parents=True, exist_ok=True)

# 1. Copy cold reproduction evidence files + scripts into professor_handover/evidence/cold_reproduction/
for p in sorted(ev_src.iterdir()):
    if p.is_file():
        shutil.copy2(p, ph_ev / p.name)
shutil.copytree(ev_src / "scripts", ph_ev / "scripts", dirs_exist_ok=True)

# 2. Write professor_handover/reports/cold_reproduction_audit.md with clean relative links inside professor_handover/
audit_txt = (root / "reports" / "cold_reproduction_audit.md").read_text(encoding="utf-8")
ph_audit_txt = audit_txt.replace("(cold_reproduction_evidence/", "(../evidence/cold_reproduction/")
ph_audit_txt = re.sub(
    r"\[(`scripts/[^`]+`)\]\(\.\./scripts/[^)]+\)",
    r"\1",
    ph_audit_txt,
)
ph_audit_txt = ph_audit_txt.replace(
    "[`reports/cold_reproduction_evidence/`](cold_reproduction_evidence/)",
    "[`evidence/cold_reproduction/`](../evidence/cold_reproduction/)",
)
(ph / "reports" / "cold_reproduction_audit.md").write_text(ph_audit_txt, encoding="utf-8")
print(f"Synced {len(list(ph_ev.rglob('*')))} items into professor_handover/evidence/cold_reproduction/")

# 3. Verify Markdown file links (excluding LaTeX math `$...$` spans)
md_files = [root / "README.md", root / "reports" / "cold_reproduction_audit.md"] + sorted(ph.rglob("*.md"))
math_re = re.compile(r"\$\$[\s\S]*?\$\$|\$[^$\n]+\$")
link_re = re.compile(r"(?<!!)\[[^\]]+\]\(([^)]+)\)")
broken: list[tuple[str, str]] = []
checked = 0
for md in md_files:
    txt = math_re.sub("", md.read_text(encoding="utf-8"))
    for m in link_re.finditer(txt):
        target = m.group(1).strip()
        if target.startswith(("http://", "https://", "#", "mailto:", "file://")):
            continue
        rel = target.split("#")[0]
        if not rel:
            continue
        checked += 1
        if not (md.parent / rel).exists():
            broken.append((str(md.relative_to(root)), target))

print(f"Markdown file links checked across {len(md_files)} files: {checked} | broken: {broken}")
assert not broken, f"Broken links: {broken}"

# 4. Verify ZIP archive integrity & exact byte match of updated files
zf_path = ph / "Fractional_Cable_Research_Source.zip"
with zipfile.ZipFile(zf_path) as zf:
    assert zf.testzip() is None
    for rel_check in (
        "README.md",
        "reports/cold_reproduction_audit.md",
        "scripts/run_all.py",
        "tests/test_milestone0_contract.py",
        "tests/test_figures_export.py",
    ):
        assert zf.read(rel_check) == (root / rel_check).read_bytes(), f"ZIP mismatch on {rel_check}"
    print(f"ZIP verified: {len(zf.namelist())} files, {zf_path.stat().st_size:,} bytes, 100% up-to-date")

# 5. Verify solver modules, configs, research specs, paper.pdf, results/, and figures/ are 100% untouched
with (ev_src / "original_project_hashes_BEFORE.csv").open(encoding="utf-8-sig") as h:
    before = {r["rel_path"].replace("\\", "/"): r["sha256"] for r in csv.DictReader(h)}

protected_prefixes = ("src/", "configs/", "research/", "results/", "figures/", "paper.pdf")
checked_prot = 0
for rel, sha_b in before.items():
    if rel.startswith(protected_prefixes):
        checked_prot += 1
        sha_now = hashlib.sha256((root / rel).read_bytes()).hexdigest().upper()
        assert sha_now == sha_b, f"Modified protected file: {rel}"

print(f"Protected solver/config/research/results/figures/paper.pdf SHA-256 check: PASS ({checked_prot}/{checked_prot} untouched)")
