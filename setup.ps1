# One-time setup for Windows (macOS and Linux: setup.sh). In PowerShell:  powershell -ExecutionPolicy Bypass -File setup.ps1
# The pinned commits must be the same as in setup.sh.
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot
foreach ($tool in "git", "pixi") { if (-not (Get-Command $tool -ErrorAction SilentlyContinue)) { throw "Install $tool first (pixi: https://pixi.sh)" } }
function Run { & $args[0] $args[1..($args.Length - 1)]; if ($LASTEXITCODE) { throw "failed: $args" } }
function Get-Repo($url, $folder, $commit) {
    if (-not (Test-Path "external/$folder")) { Run git clone -q $url "external/$folder" }
    Run git -C "external/$folder" fetch -q origin
    Run git -C "external/$folder" checkout -q $commit
}
New-Item -ItemType Directory -Force external, runs | Out-Null
Get-Repo https://github.com/christophys/MLM3_Challenges MLM3_Challenges e87da64
Get-Repo https://github.com/ben-mengz/EDMORE EDMORE 4d8f5d6
Run pixi install
Run pixi run playwright install chromium
Write-Host "Ready. Try: pixi run python -m factory.selftest"
