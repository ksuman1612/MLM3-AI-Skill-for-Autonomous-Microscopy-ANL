"""Skill factory for Challenge 3.13: an LLM drafts, runs, repairs and tunes TEM skills on EDMORE's twin.

Run from the folder skill_factory/ with the repository's virtual environment:
    ../.venv/bin/python -m factory run --task tem_autofocus
"""
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent            # skill_factory/factory
SF = HERE.parent                                  # skill_factory
ROOT = SF.parent                                  # repository root
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if not os.environ.get("EDMORE") and (ROOT / "EDMORE" / "vendor" / "emtwin").is_dir():
    os.environ["EDMORE"] = str(ROOT / "EDMORE")   # EDMORE cloned inside the repository
