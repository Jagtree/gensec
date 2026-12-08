# Meaningful line count for gensec.
#
# - Only git-tracked files (no .venv, htmlcov, caches, local norms/, scratch dirs).
# - Data and generated files are not code: CSV/JSON/Text/diff, uv.lock,
#   results/ (golden outputs) are left out.
# - Counted per area, so production code is not drowned by tests and audits.
#
# Usage:  .\cloc.ps1            summary table per area
#         .\cloc.ps1 -Detail    plus the per-language breakdown of each area

param([switch]$Detail)

$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot

$excludeLang = 'CSV,JSON,Text,diff,VSCode Workspace,SVG,XML'

# Area name -> git pathspecs
$areas = [ordered]@{
    'Source (src/)'          = @('src')
    'Tests (tests/)'         = @('tests')
    'Tools & scripts'        = @('tools', ':(glob)*.py', ':(glob)*.ps1', '.github')
    'Examples'               = @('examples')
    'Web UI (web/)'          = @('web')
    'Docs'                   = @('docs', ':(glob)*.md')
    'Audit / review probes'  = @('audit')
}

$tmp = New-Item -ItemType Directory -Force (Join-Path ([IO.Path]::GetTempPath()) 'gensec_cloc')
$rows = @()

foreach ($name in $areas.Keys) {
    $files = git ls-files -- $areas[$name] | Where-Object { $_ -notmatch '(^|/)uv\.lock$' }
    if (-not $files) { continue }
    $list = Join-Path $tmp ('{0}.txt' -f ($name -replace '[^\w]', '_'))
    $files | Set-Content -Encoding utf8 $list

    $json = cloc --list-file=$list --exclude-lang=$excludeLang --json --quiet | ConvertFrom-Json
    if (-not $json -or -not $json.SUM) { continue }
    $rows += [pscustomobject]@{
        Area    = $name
        Files   = $json.SUM.nFiles
        Blank   = $json.SUM.blank
        Comment = $json.SUM.comment
        Code    = $json.SUM.code
    }

    if ($Detail) {
        Write-Host "`n=== $name ===" -ForegroundColor Cyan
        cloc --list-file=$list --exclude-lang=$excludeLang --quiet --hide-rate
    }
}

$product = $rows | Where-Object { $_.Area -in 'Source (src/)', 'Tools & scripts', 'Web UI (web/)' }
$all     = $rows

Write-Host "`n=== gensec line count (git-tracked, data files excluded) ===" -ForegroundColor Cyan
$rows | Format-Table -AutoSize

$src   = ($rows | Where-Object Area -eq 'Source (src/)').Code
$tests = ($rows | Where-Object Area -eq 'Tests (tests/)').Code
'Product code (src + tools + web): {0,8:N0} lines' -f ($product | Measure-Object Code -Sum).Sum
'Everything above:                 {0,8:N0} lines' -f ($all | Measure-Object Code -Sum).Sum
if ($src) { 'Test / source ratio:              {0,8:N2}' -f ($tests / $src) }

Remove-Item -Recurse -Force $tmp
