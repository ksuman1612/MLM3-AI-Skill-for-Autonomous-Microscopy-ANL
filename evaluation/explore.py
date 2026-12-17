"""Visual tour of the twin (uses ground truth: exploration only, never a skill)."""
import json, math, sys, time, warnings
warnings.filterwarnings("ignore")
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client import structures as st
from mlm3 import skills

Path("runs").mkdir(exist_ok=True)
m = skills.connect(); cfg = skills._cfg(m)
mags = list(m.optics.magnification.available_values)
met = lambda: skills.metrics(m)
def setmag(x): m.optics.magnification.value = min(mags, key=lambda v: abs(math.log(v.nominal / x)))
def clean():
    m.specimen.stage.absolute_move(st.StagePosition(z=0.0, a=0.0, b=0.0))
    cfg.get_value('twin.state=' + json.dumps({"level": "perfect"}))
def grab(n=1024, t=0.5):
    t0 = time.time(); r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, n, t)
    return r.data.astype(float), r.metadata.binary_result.pixel_size.x * 1e6 * r.data.shape[1], time.time() - t0
def limits(im):
    """Grey limits from inside the illuminated disc, so the dark surround does not hide the particles."""
    from scipy.ndimage import binary_erosion
    lit = im > 0.5 * np.percentile(im, 98)
    if 0.02 < lit.mean() < 0.98:
        inner = binary_erosion(lit, iterations=12)
        if inner.any(): return np.percentile(im[inner], (0.3, 99.7))
    return np.percentile(im, (0.5, 99.5))
def sheet(name, items, cols):
    rows = -(-len(items) // cols)
    fig, ax = plt.subplots(rows, cols, figsize=(3.6 * cols, 3.9 * rows), layout="constrained", squeeze=False)
    for a in ax.flat: a.axis("off")
    for a, (title, im) in zip(ax.flat, items):
        lo, hi = limits(im); a.imshow(im, cmap="gray", vmin=lo, vmax=max(hi, lo + 1)); a.set_title(title, fontsize=10)
    fig.savefig("runs/explore_%s.png" % name, dpi=70); plt.close(fig)
def part(name, f):
    try: print("\n##", name, flush=True); f()
    except Exception as e: print("ERROR", repr(e)[:300], flush=True)

def mag():
    clean(); skills.prepare(m, "tem_autofocus", 1); out = []
    print({k: round(v, 3) for k, v in met().items() if isinstance(v, (int, float))})
    for x in (8300, 20000, 50000, 98000, 190000, 410000):
        setmag(x); im, w, dt = grab(); out.append(("%dx, field %.2f µm, %.1f s" % (x, w, dt), im)); print(out[-1][0], "mean %.0f" % im.mean())
    sheet("mag", out, 3)
def tilt():
    clean(); out = []
    skills._base(m, "Au_on_holey_carbon", 1, 98000)
    p = m.specimen.stage.position
    for z in (0.0, 5e-6):
        for a in (0, 10):
            m.specimen.stage.absolute_move(st.StagePosition(x=p.x, y=p.y, z=z, a=math.radians(a), b=0.0))
            im, w, dt = grab(); out.append(("Z %+.0f µm, tilt %d°, height error %.1f µm" % (z * 1e6, a, met()["eucentricZ_um"]), im)); print(out[-1][0], "defocus %.0f" % met()["defocus_nm"])
    m.specimen.stage.absolute_move(st.StagePosition(x=p.x, y=p.y, z=0.0, a=0.0, b=0.0)); sheet("tilt", out, 4)
def height():
    for s in range(1, 7):
        clean(); skills.prepare(m, "eucentric_height", s); a = met()
        print("seed", s, "height %.1f um, defocus %.0f nm, beamShift %.2f" % (a["eucentricZ_um"], a["defocus_nm"], a["beamShift"]))
def c2():
    out = []
    for s in (1, 2, 3):
        clean(); skills.prepare(m, "center_c2_aperture", s); a = met()["c2Aperture"]; im, _, _ = grab(); t0 = time.time()
        r = m.auto_functions.run_aperture_centering(st.RunApertureCenteringSettings(aperture_mechanism_type="C2"))
        dt = time.time() - t0; b = met()["c2Aperture"]; im2, _, _ = grab()
        out += [("seed %d before: %.3f" % (s, a), im), ("after vendor function: %.4f" % b, im2)]
        print("seed", s, "c2 %.3f -> %.4f in %.1f s, pass %s" % (a, b, dt, b < 0.01), r.quality)
    sheet("c2", out, 6)
def vfocus():
    for s in (1, 2, 4):
        clean(); skills.prepare(m, "tem_autofocus", s); a = met()["defocus_nm"]; t0 = time.time()
        r = m.auto_functions.run_beam_tilt_auto_focus(st.RunBeamTiltAutoFocusSettings(camera_detector=CameraType.BM_CETA))
        print("seed", s, "defocus %.0f -> %.0f nm in %.1f s" % (a, met()["defocus_nm"], time.time() - t0), str(r)[:120])
def specimens():
    clean(); out = []
    for name in json.loads(cfg.get_value("twin.mexamples")):
        if name == "Si_wedge_dislocations": continue   # 148 s per frame
        skills._base(m, name, 1, 50000); im, w, dt = grab(); out.append(("%s\n%.2f µm, %.1f s" % (name, w, dt), im)); print(name, "%.1f s" % dt, flush=True)
    sheet("specimens", out, 6)
if __name__ == "__main__":
    for n in sys.argv[1:] or ("mag", "tilt", "height", "c2", "vfocus", "specimens"): part(n, globals()[n])
