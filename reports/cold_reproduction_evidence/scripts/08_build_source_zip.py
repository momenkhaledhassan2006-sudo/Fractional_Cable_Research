"""Deterministically build professor_handover/Fractional_Cable_Research_Source.zip
from the publishable repository tree (excluding paper.pdf, .git, venvs, caches,
tmp, professor_handover, and reports/cold_reproduction_evidence).
"""
from __future__ import annotations

import sys
import zipfile
from pathlib import Path

repo_root = Path(sys.argv[1]).resolve()
zip_out = Path(sys.argv[2]).resolve()

INCLUDE_ROOT_FILES = [
    ".gitignore",
    "README.md",
    "pyproject.toml",
    "requirements-dev.txt",
    "requirements.txt",
]
INCLUDE_DIRS = [
    "configs",
    "figures",
    "logs",
    "reports",
    "research",
    "results",
    "scripts",
    "src",
    "tests",
]
EXCLUDE_DIR_NAMES = {
    "__pycache__",
    ".pytest_cache",
    "cold_reproduction_evidence",
    ".git",
    ".venv",
    "venv",
    "tmp",
    "professor_handover",
}
EXCLUDE_SUFFIXES = {".pyc", ".pyo", ".pyd"}
EXCLUDE_FILENAMES = {"paper.pdf", ".DS_Store", "Thumbs.db"}

entries: list[Path] = []
for rf in INCLUDE_ROOT_FILES:
    p = repo_root / rf
    if not p.is_file():
        raise FileNotFoundError(f"Missing required root file: {p}")
    entries.append(p)

for d in INCLUDE_DIRS:
    base = repo_root / d
    for p in sorted(base.rglob("*")):
        if not p.is_file():
            continue
        rel_parts = set(p.relative_to(repo_root).parts)
        if rel_parts & EXCLUDE_DIR_NAMES:
            continue
        if p.suffix.lower() in EXCLUDE_SUFFIXES or p.name in EXCLUDE_FILENAMES:
            continue
        entries.append(p)

zip_out.parent.mkdir(parents=True, exist_ok=True)
with zipfile.ZipFile(zip_out, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
    for p in entries:
        arcname = p.relative_to(repo_root).as_posix()
        zf.write(p, arcname=arcname)

with zipfile.ZipFile(zip_out, "r") as zf:
    bad = zf.testzip()
    assert bad is None, f"Corrupt zip entry: {bad}"
    names = zf.namelist()
    assert "paper.pdf" not in names
    assert not any("__pycache__" in n or n.endswith(".pyc") for n in names)
    assert not any(n.startswith(("professor_handover/", "tmp/", ".git/")) for n in names)

print(f"Built {zip_out} ({zip_out.stat().st_size:,} bytes, {len(entries)} files)")
