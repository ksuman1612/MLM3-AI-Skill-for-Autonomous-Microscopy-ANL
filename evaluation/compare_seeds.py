"""Start state of every task for several seeds, each from a clean column (exploration only: reads ground truth)."""
import sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
sys.argv = sys.argv[:1]
import explore as e
from mlm3 import skills

seeds = (1, 2, 3, 4, 5)
fig, ax = plt.subplots(5, len(seeds), figsize=(3.3 * len(seeds), 18.5), layout="constrained")
for i, task in enumerate(skills.TASKS):
    for j, s in enumerate(seeds):
        e.clean()
        params, truth = skills.prepare(e.m, task, s)
        k = e.met()
        im, w, dt = e.grab()
        label = {"tem_autofocus": "defocus %.0f nm" % k["defocus_nm"],
                 "eucentric_height": "height error %.1f µm" % k["eucentricZ_um"],
                 "center_c2_aperture": "C2 metric %.3f" % k["c2Aperture"],
                 "find_particles": "size %s, aspect %s" % (params.get("size_nm"), params.get("aspect")),
                 "raster_count": "corner (%.1f, %.1f) µm" % tuple(v / 1e3 for v in params.get("region_nm", [0, 0])[:2])}[task]
        extra = ""
        if task == "find_particles":
            extra = " true=%d" % skills.check(e.m, task, params, truth, {})[1]["true"]
        if task == "raster_count":
            extra = " true=%d" % skills.check(e.m, task, params, truth, {})[1]["true"]
        print("%-19s seed %d  %s%s  mean %.0f" % (task, s, label, extra, im.mean()), flush=True)
        a = ax[i, j]; lo, hi = e.limits(im)
        a.imshow(im, cmap="gray", vmin=lo, vmax=max(hi, lo + 1)); a.set_xticks([]); a.set_yticks([])
        a.set_title("seed %d: %s%s" % (s, label, extra), fontsize=8)
        if j == 0: a.set_ylabel("%s (%.2f µm)" % (task, w))
fig.savefig("runs/compare_seeds.png", dpi=75)
