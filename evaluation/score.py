"""Score one skill folder on chosen seeds, keeping what the skill returned. python evaluation/score.py folder task first n [port]"""
import sys, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
from mlm3 import skills
folder, task, first, n = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
m = skills.connect(int(sys.argv[5]) if len(sys.argv) > 5 else 7525); mod = skills.load_skills(folder)[task]; oks, ts = [], []
for s in range(first, first + n):
    params, truth = skills.prepare(m, task, s); a = skills.metrics(m); t = time.time()
    try: out = mod.run(m, **params)
    except Exception as ex: out = {"error": repr(ex)[:200]}
    ts.append(time.time() - t); ok, det = skills.check(m, task, params, truth, out); oks.append(ok)
    print("seed %d start %.0f %s %.1f s %s | %s" % (s, a["defocus_nm"], "ok  " if ok else "FAIL", ts[-1], {k: round(v, 1) for k, v in det.items()}, out), flush=True)
print("rate %.2f, mean %.1f s, score %.3f" % (np.mean(oks), np.mean(ts), np.mean(oks) / (1 + np.mean(ts) / 300)))
