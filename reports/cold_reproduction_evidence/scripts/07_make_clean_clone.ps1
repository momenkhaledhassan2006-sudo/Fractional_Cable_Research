# Build a GitHub-like clean clone: exactly the files git would publish from the original
# working tree (tracked + untracked-but-not-ignored, honouring .gitignore), excluding this
# audit's own new evidence files. paper.pdf and professor_handover/ are excluded by .gitignore.
param(
  [string]$Src = 'd:\Fractional_Cable_Research',
  [string]$Dst = 'd:\Fractional_Cable_Research\tmp\cold_reproduction\clean_clone'
)
$ErrorActionPreference = 'Stop'
if (Test-Path $Dst) { throw "Destination exists: $Dst" }
Push-Location $Src
$files = git ls-files --cached --others --exclude-standard | Where-Object { $_ -notmatch '^reports/cold_reproduction_evidence/' -and $_ -ne 'reports/cold_reproduction_audit.md' }
$deleted = git ls-files --deleted
Pop-Location
$files = $files | Where-Object { $deleted -notcontains $_ } | Sort-Object -Unique
foreach ($f in $files) {
  $s = Join-Path $Src $f; $d = Join-Path $Dst $f
  New-Item -ItemType Directory -Force -Path (Split-Path $d) | Out-Null
  Copy-Item -LiteralPath $s -Destination $d
}
"Publishable files copied: $($files.Count)"
$files | Group-Object { ($_ -split '/')[0] } | ForEach-Object { "  {0,-22} {1,4} files" -f $_.Name, $_.Count }
"paper.pdf present in clone: $(Test-Path (Join-Path $Dst 'paper.pdf'))"
"professor_handover present in clone: $(Test-Path (Join-Path $Dst 'professor_handover'))"
$sz = (Get-ChildItem $Dst -Recurse -File | Measure-Object Length -Sum)
"Total: {0} files, {1:N2} MB; largest: {2}" -f $sz.Count, ($sz.Sum/1MB), ((Get-ChildItem $Dst -Recurse -File | Sort-Object Length -Descending | Select-Object -First 1 | ForEach-Object { "$($_.Name) $([math]::Round($_.Length/1MB,2)) MB" }))
