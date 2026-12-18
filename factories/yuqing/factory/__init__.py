"""Skill factory for Challenge 3.13: an LLM drafts, runs, repairs and tunes TEM skills on EDMORE's twin.

Run from this folder with an environment that has `mlm3` on the import path and EDMORE located, e.g. in this
repository:
    pixi run python -m factory run --task tem_autofocus
"""
import importlib.util
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent            # <factory folder>/factory
SF = HERE.parent                                  # the factory folder itself
ROOT = SF.parent                                  # the folder it sits in

# `mlm3` and EDMORE come from the environment: in this repository pixi's activation puts
# external/MLM3_Challenges on PYTHONPATH and sets EDMORE. Only when that is missing do we fall back to the
# original layout, where this folder sat inside a checkout of MLM3_Challenges next to mlm3/ and EDMORE/.
if importlib.util.find_spec("mlm3") is None and str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if not os.environ.get("EDMORE") and (ROOT / "EDMORE" / "vendor" / "emtwin").is_dir():
    os.environ["EDMORE"] = str(ROOT / "EDMORE")

DEFAULT_PORT = 7524      # the twin port every command uses unless --port or FACTORY_TWIN_PORT says otherwise


def twin_port():
    """The twin port of this process and of every subprocess it starts. `factory run --port` sets the variable."""
    return int(os.environ.get("FACTORY_TWIN_PORT") or DEFAULT_PORT)
