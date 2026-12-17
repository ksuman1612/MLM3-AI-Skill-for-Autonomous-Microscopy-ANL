"""Check the installation without any LLM call: score a finished skill on a fresh twin.

    python -m factory.selftest [task] [--skill file.py] [--port 7530]"""
import argparse
import shutil
from pathlib import Path

from . import checker, loop

ap = argparse.ArgumentParser()
ap.add_argument("task", nargs="?", default="tem_autofocus")
ap.add_argument("--skill", help="default: skills/<task>.py")
ap.add_argument("--port", type=int, default=7530)
a = ap.parse_args()
source = Path(a.skill or loop.ROOT / "skills" / (a.task + ".py")).read_text(encoding="utf-8")
print("rule checker:", checker.check(source) or "ok")
f = loop.Factory(a.task, dict(calls=0, port=a.port))
path = f.dir / "v00" / (a.task + ".py")
path.parent.mkdir()
path.write_text(source, encoding="utf-8")
print(loop.evidence(f.test(path, loop.span(f.task["seeds"]["train"]), "train"), failures=1, passes=0))
shutil.rmtree(f.dir)
