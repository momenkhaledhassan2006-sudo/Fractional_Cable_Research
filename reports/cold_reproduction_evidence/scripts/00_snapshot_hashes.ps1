# Snapshot SHA256 of every file in a directory tree (excluding VCS/venv/caches/cold-repro area).
# Usage: powershell -File 00_snapshot_hashes.ps1 -Root <dir> -Out <csv>
param([Parameter(Mandatory)][string]$Root, [Parameter(Mandatory)][string]$Out)
$rootFull = (Resolve-Path $Root).Path.TrimEnd('\')
Get-ChildItem -LiteralPath $rootFull -Recurse -File -Force |
  Where-Object { $_.FullName -notmatch '\\(\.git|\.venv[^\\]*|venv|__pycache__|\.pytest_cache|tmp)\\' -and $_.FullName -notmatch '\\reports\\cold_reproduction_evidence\\' -and $_.Name -ne 'cold_reproduction_audit.md' } |
  Sort-Object FullName |
  ForEach-Object {
    [pscustomobject]@{
      rel_path = $_.FullName.Substring($rootFull.Length + 1)
      bytes    = $_.Length
      mtime    = $_.LastWriteTimeUtc.ToString('yyyy-MM-ddTHH:mm:ss.fffZ')
      sha256   = (Get-FileHash -LiteralPath $_.FullName -Algorithm SHA256).Hash
    }
  } | Export-Csv -LiteralPath $Out -NoTypeInformation -Encoding utf8
Write-Output ("Wrote {0} rows to {1}" -f (Import-Csv $Out).Count, $Out)
