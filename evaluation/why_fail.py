"""What do the failing specimens look like at the start view? Image, FFT and wide view, with the twin's own description."""
import json, math, sys, time, warnings; warnings.filterwarnings("ignore"); sys.path.insert(0, ".")
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from factory import evaluate, twin
from mlm3 import skills
from pathlib import Path; Path("runs/tmp").mkdir(parents=True, exist_ok=True)
names = ["SrTiO3_ion_milled", "Si3N4_ceramic_IGF", "steel_P_segregation", "Au_on_holey_carbon"]
fig, ax = plt.subplots(3, 8, figsize=(26, 10.2), layout="constrained")
with twin.fresh(7581, "runs/tmp/why.log"):
    m = skills.connect(7581); cfg = skills._cfg(m); mags = list(m.optics.magnification.available_values); f = m.optics.focusing.tem
    def shot(mag, n=512):
        m.optics.magnification.value = min(mags, key=lambda v: abs(math.log(v.nominal / mag))); t = time.time()
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, n, 0.2); im = np.asarray(r.data, float)
        return im, r.metadata.binary_result.pixel_size.x * 1e6 * n, time.time() - t
    c = 0
    for name in names:
        for seed in ((1, 3) if name != names[-1] else (1, 3)):
            evaluate.prepare_stress(m, skills, {"seed": seed, "specimen": name}); f.defocus += (1500 - skills.metrics(m)["defocus_nm"]) * 1e-9
            im, w, dt = shot(200000); last = json.loads(cfg.get_value("twin.mtruth"))["last"]; shotn = 0.0093 * math.sqrt(11500 / max(im.mean(), 1))
            print("%s seed %d: mean %.0f, contrast %.4f, %.1f s, lod %s, objects %s" % (name, seed, im.mean(), im.std() / im.mean(), dt, last.get("lod"), json.dumps(last.get("objects"))[:330]), flush=True)
            F = np.log(np.abs(np.fft.fftshift(np.fft.fft2((im - im.mean()) * np.outer(np.hanning(512), np.hanning(512))))) ** 2 + 1)
            wide, W, dt2 = shot(7300)
            for i, (a, t) in enumerate(((im, "%s seed %d\n%.2f µm, contrast %.3f" % (name, seed, w, im.std() / im.mean())), (F, "FFT"), (wide, "%.1f µm wide view, %.0f s" % (W, dt2)))):
                lo, hi = np.percentile(a, (0.5, 99.7)); ax[i, c].imshow(a, cmap="gray", vmin=lo, vmax=max(hi, lo + 1e-6)); ax[i, c].axis("off"); ax[i, c].set_title(t, fontsize=10)
            c += 1
fig.savefig("runs/why_fail.png", dpi=55)
