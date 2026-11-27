# Create the isolated cold-reproduction workspace from the ORIGINAL project inputs only.
# Copies: source, tests, configs, research specs, scripts, packaging/dependency files,
#         governance reports (required by tests/test_milestone0_contract.py) and paper.pdf
#         (input reference required by tests/test_milestone0_contract.py::test_reference_files_present).
# Excludes ALL generated outputs: results/, figures/, logs/, professor_handover/, caches, .git, venvs.
param(
  [string]$Src = 'd:\Fractional_Cable_Research',
  [string]$Dst = 'd:\Fractional_Cable_Research\tmp\cold_reproduction\workspace'
)
$ErrorActionPreference = 'Stop'
if (Test-Path $Dst) { throw "Destination already exists: $Dst (refusing to reuse a non-empty workspace)" }
New-Item -ItemType Directory -Path $Dst | Out-Null
$dirs  = 'src','tests','configs','research','scripts','reports'
$files = 'pyproject.toml','requirements.txt','requirements-dev.txt','README.md','.gitignore','paper.pdf'
foreach ($d in $dirs) {
  robocopy (Join-Path $Src $d) (Join-Path $Dst $d) /E /NFL /NDL /NJH /NJS /NP /XD __pycache__ .pytest_cache cold_reproduction_evidence /XF *.pyc cold_reproduction_audit.md | Out-Null
  if ($LASTEXITCODE -ge 8) { throw "robocopy failed for $d ($LASTEXITCODE)" }
}
foreach ($f in $files) { Copy-Item -LiteralPath (Join-Path $Src $f) -Destination (Join-Path $Dst $f) }
# Empty output directories (cold start)
foreach ($o in 'results','figures','logs') { New-Item -ItemType Directory -Path (Join-Path $Dst $o) | Out-Null }
Write-Output "Workspace created at $Dst"
Get-ChildItem -LiteralPath $Dst -Force | Format-Table Mode, Name -AutoSize | Out-String | Write-Output
foreach ($o in 'results','figures','logs') { "{0}: {1} files" -f $o, (Get-ChildItem -LiteralPath (Join-Path $Dst $o) -Recurse -File -Force).Count }
"Generated-output files anywhere in workspace (*.npz, results/figures CSV/PNG/PDF):"
(Get-ChildItem -LiteralPath $Dst -Recurse -File -Force -Include *.npz,*.png | Measure-Object).Count
