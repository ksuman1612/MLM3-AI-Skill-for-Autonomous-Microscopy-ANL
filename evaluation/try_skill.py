"""Watch a finished skill work in the twin window. Start the window first (pixi run twin-gui), then in another terminal:

    pixi run python evaluation/try_skill.py tem_autofocus 4
    pixi run python evaluation/try_skill.py center_c2_aperture 2 --skill path/to/other.py --port 7524"""
import argparse
import importlib.util
import json
import time
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")
from autoscript_tem_microscope_client.enumerations import CameraType
from mlm3 import skills

ap = argparse.ArgumentParser()
ap.add_argument("task", choices=skills.TASKS)
ap.add_argument("seed", type=int, nargs="?", default=1, help="any number: each one is another start")
ap.add_argument("--skill", help="default: skills/<task>.py")
ap.add_argument("--port", type=int, default=7524)
ap.add_argument("--no-wait", action="store_true")
a = ap.parse_args()
path = Path(a.skill or Path(__file__).resolve().parents[1] / "skills" / (a.task + ".py"))
spec = importlib.util.spec_from_file_location("skill", path)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

m = skills.connect(a.port)
look = lambda: m.acquisition.acquire_camera_image(CameraType.BM_CETA, 1024, 0.5)
params, truth = skills.prepare(m, a.task, a.seed)
look()
print("\nBEFORE: %s, start %d %s. Look at the image in the twin window." % (a.task, a.seed, params or ""))
if not a.no_wait:
    input("Press Enter to run the skill ... ")
t = time.time()
out = mod.run(m, **params)
dt = time.time() - t
ok, detail = skills.check(m, a.task, params, truth, out)
look()
print("AFTER:  %s in %.1f s. True result: %s" % ("PASS" if ok else "FAIL", dt, json.dumps(detail, default=str)))
print("The skill itself says: verified = %s" % (out or {}).get("verified", "not reported"))
