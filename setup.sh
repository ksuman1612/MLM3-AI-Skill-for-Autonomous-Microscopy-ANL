#!/usr/bin/env bash
# One-time setup for macOS and Linux (Windows: setup.ps1): the organizers' repositories, pinned, then the Python environment.
set -euo pipefail
cd "$(dirname "$0")"
command -v git >/dev/null || { echo "Install git first."; exit 1; }
command -v pixi >/dev/null || { echo "Install pixi first: https://pixi.sh"; exit 1; }
get() {  # url folder commit
  [ -d "external/$2" ] || git clone -q "$1" "external/$2"
  git -C "external/$2" fetch -q origin      # an older clone does not have the pinned commit yet
  git -C "external/$2" checkout -q "$3"
}
mkdir -p external runs
# 17 Dec 2026, the version of the final scoring: same start for a seed whatever ran before, positions graded in the frame a skill
# sees, exact stage moves in find_particles and raster_count. Both must be updated together.
get https://github.com/christophys/MLM3_Challenges MLM3_Challenges e87da64
get https://github.com/ben-mengz/EDMORE EDMORE 4d8f5d6
pixi install
pixi run playwright install chromium
echo "Ready. Try: pixi run python -m factory.selftest"
