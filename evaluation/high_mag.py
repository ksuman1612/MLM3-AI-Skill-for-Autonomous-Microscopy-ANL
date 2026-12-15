"""Autofocus where atoms appear: same start defocus as the official task, higher magnification, hidden height offset."""
import math, sys, time, warnings; warnings.filterwarnings("ignore"); sys.path.insert(0, ".")
import importlib.util
from pathlib import Path; Path("runs/tmp").mkdir(parents=True, exist_ok=True)
from factory import evaluate, twin
from mlm3 import skills
def load(p):
    s = importlib.util.spec_from_file_location("s%d" % abs(hash(p)), p); k = importlib.util.module_from_spec(s); s.loader.exec_module(k); return k
mods = {"v02": load("skills/tem_autofocus.py"), "v4": load("reference/tem_autofocus_handmade_v4.py")}
with twin.fresh(7582, "runs/tmp/hm.log"):
    m = skills.connect(7582); mags = list(m.optics.magnification.available_values)
    for mag in (410000, 660000, 1050000):
        for name, mod in mods.items():
            for seed in (1, 2, 3):
                skills.prepare(m, "tem_autofocus", seed); evaluate.decouple_lens(m, skills, seed)
                m.optics.magnification.value = min(mags, key=lambda v: abs(math.log(v.nominal / mag)))
                a = skills.metrics(m)["defocus_nm"]; t = time.time()
                try: v = mod.run(m).get("verified")
                except Exception as e: v = "error " + repr(e)[:80]
                d = skills.metrics(m)["defocus_nm"]
                print("%7d x %s seed %d: %.0f -> %.0f nm %s self-check %s %.1f s" % (mag, name, seed, a, d, "ok" if abs(d) < 50 else "FAIL", v, time.time() - t), flush=True)
