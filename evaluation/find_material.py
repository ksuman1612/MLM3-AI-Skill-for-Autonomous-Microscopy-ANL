"""Failing specimens: how far from the start view is the material, and does the skill focus when it starts on it?"""
import math, sys, time, warnings; warnings.filterwarnings("ignore"); sys.path.insert(0, ".")
import importlib.util
from pathlib import Path; Path("runs/tmp").mkdir(parents=True, exist_ok=True)
import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition
from factory import evaluate, twin
from mlm3 import skills
spec = importlib.util.spec_from_file_location("v02", "skills/tem_autofocus.py")
v02 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v02)
with twin.fresh(7583, "runs/tmp/fm.log"):
    m = skills.connect(7583)
    for name in ("SrTiO3_ion_milled", "Si3N4_ceramic_IGF", "steel_P_segregation"):
        case = {"seed": 1, "specimen": name}
        evaluate.prepare_stress(m, skills, case); p = m.specimen.stage.position; x0, y0 = p.x, p.y; hits = []
        for r in (3, 6, 10, 15, 22, 32, 45, 65):
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                m.specimen.stage.absolute_move(StagePosition(x=x0 + dx * r * 1e-6, y=y0 + dy * r * 1e-6)); t = time.time()
                im = np.asarray(m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, 0.2).data, float)
                c, shot = im.std() / im.mean(), 0.0222 * math.sqrt(11560 / max(im.mean(), 1))  # empty view, measured at 512 px, 0.2 s
                vac = c < 1.15 * shot
                print("%s  (%+.1f, %+.1f) um: mean %.0f contrast %.4f (shot noise %.4f) %s %.1f s" % (name, dx * r, dy * r, im.mean(), c, shot, "vacuum" if vac else "MATERIAL", time.time() - t), flush=True)
                if not vac: hits.append((dx * r, dy * r))
            if hits: break
        for dx, dy in hits[:2]:
            evaluate.prepare_stress(m, skills, case)
            m.specimen.stage.absolute_move(StagePosition(x=x0 + dx * 1e-6, y=y0 + dy * 1e-6)); a = skills.metrics(m)["defocus_nm"]; t = time.time()
            try: out = v02.run(m).get("verified")
            except Exception as e: out = "error " + repr(e)[:80]
            d = skills.metrics(m)["defocus_nm"]
            print("  v02 started at (%+.1f, %+.1f): %.0f -> %.0f nm %s, self-check %s, %.1f s" % (dx, dy, a, d, "ok" if abs(d) < 50 else "FAIL", out, time.time() - t), flush=True)
