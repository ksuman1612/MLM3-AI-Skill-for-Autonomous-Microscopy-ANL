#!/usr/bin/env bash
# One-time setup: the organizers' repositories (pinned to the versions we tested), then the Python environment.
set -euo pipefail
cd "$(dirname "$0")"
command -v pixi >/dev/null || { echo "Install pixi first: https://pixi.sh"; exit 1; }
get() {  # url folder commit
  [ -d "external/$2" ] || git clone -q "$1" "external/$2"
  git -C "external/$2" checkout -q "$3"
}
mkdir -p external runs
get https://github.com/christophys/MLM3_Challenges MLM3_Challenges c1c12eb
get https://github.com/ben-mengz/EDMORE EDMORE 82263a1
pixi install
pixi run playwright install chromium
echo "Ready. Try: pixi run python -m factory.selftest"
