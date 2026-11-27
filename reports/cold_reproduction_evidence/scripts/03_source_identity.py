"""Verify the cold workspace inputs are byte-identical to the original project inputs
and that no generated outputs were carried over.

Usage: python 03_source_identity.py <original_root> <workspace_root>
"""
from __future__ import annotations

import hashlib
import sys
from pathlib import Path

orig = Path(sys.argv[1]).resolve()
work = Path(sys.argv[2]).resolve()

INPUT_DIRS = ["src", "tests", "configs", "research", "scripts", "reports"]
INPUT_FILES = ["pyproject.toml", "requirements.txt", "requirements-dev.txt", "README.md", ".gitignore", "paper.pdf"]
SKIP_PARTS = {"__pycache__", ".pytest_cache", "cold_reproduction_evidence"}
SKIP_NAMES = {"cold_reproduction_audit.md"}


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest().upper()


def listing(root: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    for d in INPUT_DIRS:
        for p in sorted((root / d).rglob("*")):
            if p.is_file() and not (SKIP_PARTS & set(p.parts)) and p.suffix != ".pyc" and p.name not in SKIP_NAMES:
                out[p.relative_to(root).as_posix()] = sha(p)
    for f in INPUT_FILES:
        out[f] = sha(root / f)
    return out


lo, lw = listing(orig), listing(work)
missing = sorted(set(lo) - set(lw))
extra = sorted(set(lw) - set(lo))
diff = sorted(k for k in set(lo) & set(lw) if lo[k] != lw[k])
print(f"original input files: {len(lo)} | workspace input files: {len(lw)}")
print(f"missing in workspace: {missing}")
print(f"extra in workspace:   {extra}")
print(f"content mismatches:   {diff}")
for k in sorted(lo):
    if k.startswith(("src/", "scripts/", "configs/")):
        print(f"  {lw.get(k, 'MISSING')[:16]}  {k}")

gen = [p.relative_to(work).as_posix() for p in work.rglob("*")
       if p.is_file() and ".venv" not in p.parts and p.suffix.lower() in {".npz", ".png"}]
gen += [p.relative_to(work).as_posix() for d in ("results", "figures", "logs") for p in (work / d).rglob("*") if p.is_file()]
print(f"pre-run generated outputs present in workspace (npz/png or anything in results|figures|logs): {gen}")
ok = not missing and not extra and not diff and not gen
print("SOURCE_IDENTITY:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
