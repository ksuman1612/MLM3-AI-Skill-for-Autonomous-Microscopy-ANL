"""The skill factory. Finds the organizers' repositories in external/ by itself, so it runs the same on macOS, Linux and Windows."""
import os
import sys
from pathlib import Path

_external = Path(__file__).resolve().parents[1] / "external"
if not Path(os.environ.get("EDMORE", "?")).is_dir() and (_external / "EDMORE").is_dir():
    os.environ["EDMORE"] = str(_external / "EDMORE")
if (_external / "MLM3_Challenges").is_dir() and str(_external / "MLM3_Challenges") not in sys.path:
    sys.path.append(str(_external / "MLM3_Challenges"))
os.environ.setdefault("TEM_TWIN_WAVE_CACHE", "1")                    # the twin keeps fewer waves in memory
