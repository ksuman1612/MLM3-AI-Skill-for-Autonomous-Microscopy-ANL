"""Pictures of every skill before and after, per start, with the official prepare and check, for inspection by eye.

    pixi run python evaluation/gallery.py [skills] [--first-seed 100] [--seeds 5] [--out results/gallery] [--port 7560]

Taking extra pictures costs time, so the times here are not scores; evaluation/official_check.py gives those."""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from factory import twin
from mlm3 import skills
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from matplotlib import font_manager
for font in (Path.home() / "Library/Fonts").glob("cmunss.*"):        # our usual font where it is installed, else the default one
    font_manager.fontManager.addfont(str(font))
HAVE = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.size": 12, "font.family": ["CMU Sans Serif"] * ("CMU Sans Serif" in HAVE) + ["DejaVu Sans"], "axes.unicode_minus": False})
BLUE, RED, ORANGE = "#0072B2", "#D55E00", "#F0E442"                  # Okabe-Ito: found, missed, wrong
ap = argparse.ArgumentParser()
ap.add_argument("folder", nargs="?", default="skills")
ap.add_argument("--first-seed", type=int, default=100)
ap.add_argument("--seeds", type=int, default=5)
ap.add_argument("--tasks", nargs="*", default=["tem_autofocus", "eucentric_height", "center_c2_aperture", "find_particles", "raster_count"])
ap.add_argument("--out", default="results/gallery")
ap.add_argument("--port", type=int, default=7560)
a = ap.parse_args()
OUT = Path(a.out)
OUT.mkdir(parents=True, exist_ok=True)
Path("runs").mkdir(exist_ok=True)


def centre(m):
    return json.loads(skills._cfg(m).get_value("twin.mtruth"))["last"]["centre_nm"]


def grab(m, size=1024, exposure=0.5):
    r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exposure)
    return np.asarray(r.data, float), float(r.metadata.binary_result.pixel_size.x) * 1e9


def stretch(im):
    lo, hi = np.percentile(im, (0.5, 99.5))
    return np.clip((im - lo) / max(hi - lo, 1e-9), 0, 1)


def tilt_pair(m):
    """The same view without and with 5 degrees of tilt. At the eucentric height the picture does not move."""
    st, i0 = m.specimen.stage, m.optics.intensity
    m.optics.intensity = 0.6
    q = st.position
    one, px = grab(m)
    st.absolute_move(StagePosition(a=q.a + np.deg2rad(5)))
    two, _ = grab(m)
    st.absolute_move(StagePosition(a=q.a))
    m.optics.intensity = i0
    return one, two, px


def beam_pair(m):
    """The beam at two intensities. With a centred aperture its centre stays where it is."""
    i0 = m.optics.intensity
    res = []
    for i in (0.4723, 0.4440):
        m.optics.intensity = i
        im, px = grab(m)
        res.append(im)
    m.optics.intensity = i0
    return res[0], res[1], px


def beam_centre(im):
    s = ndi.gaussian_filter(im, 2)
    return np.array(ndi.center_of_mass(s > 0.5 * np.percentile(s, 99.5)))[::-1]


def to_pixels(xy, c, px, n, t):
    """Specimen nm to image column and row, for an image turned by t against the stage axes."""
    d = np.atleast_2d(np.asarray(xy, float)) - c
    return n / 2 + (d[:, 0] * np.cos(t) - d[:, 1] * np.sin(t)) / px, n / 2 - (d[:, 0] * np.sin(t) + d[:, 1] * np.cos(t)) / px


def register(im, xy, c, px):
    """Angle and small shift that put the true particles onto the dark spots of the image."""
    n = im.shape[0]
    f = ndi.gaussian_filter(im, 1.5)
    f = f / np.maximum(ndi.uniform_filter(f, 61), 1) - 1
    f = np.clip(f / f.std(), -4, 4)

    def score(t, dx=0.0, dy=0.0):
        u, v = to_pixels(xy, c, px, n, t)
        u, v = u + dx, v + dy
        ok = (u > 8) & (v > 8) & (u < n - 8) & (v < n - 8)
        return -ndi.map_coordinates(f, [v[ok], u[ok]], order=1).mean() if ok.sum() > 10 else -9
    t = max(np.deg2rad(np.arange(0, 360, 0.2)), key=score)
    for _ in range(2):
        dx, dy = max(((i, j) for i in np.arange(-12, 13) for j in np.arange(-12, 13)), key=lambda s: score(t, *s))
        t = max(t + np.deg2rad(np.arange(-0.6, 0.61, 0.05)), key=lambda q: score(q, dx, dy))
    return t, dx, dy, score(t, dx, dy)


def overlay(task, seed, shots, params, truth, out, ok, det):
    im, px, c = max(shots, key=lambda s: (s[0].shape[0], s[3]))[:3]     # the skill's own last picture at its largest size
    n, o = im.shape[0], np.array(truth["offset_nm"])
    sample = "MgO_Au_ZnO_powder" if task == "find_particles" else "Au_on_holey_carbon"
    h = n * px / 2 * 1.5
    every = skills._particles(sample, c[0] - h, c[1] - h, c[0] + h, c[1] + h)
    big = [p for p in every if p["equivalent_diameter_nm"] > 4 * px] or every
    t, dx, dy, s = register(im, [(p["x_nm"], p["y_nm"]) for p in big], c, px)
    put = lambda xy: [q + d for q, d in zip(to_pixels(xy, c, px, n, t), (dx, dy))]
    f, ax = plt.subplots(1, 2, figsize=(17, 9.8), constrained_layout=True)
    for x in ax:
        x.imshow(stretch(im), cmap="gray", extent=[0, n * px / 1000, n * px / 1000, 0])
        x.set_xlabel("µm")
    k = px / 1000
    if task == "find_particles":
        x0, y0 = np.array(truth["centre_nm"]) + o
        box = [x0 - 3000, y0 - 3000, x0 + 3000, y0 + 3000]
        lo, hi = params["size_nm"], params["aspect"]
        ps = [p for p in skills._particles(sample, *box) if lo[0] <= p["equivalent_diameter_nm"] <= lo[1] and hi[0] <= skills._aspect(p) <= hi[1]]
        used, wrong = set(), []
        for q in np.array(out.get("positions_nm", []), float).reshape(-1, 2) + o:
            hit = next((i for i, p in enumerate(ps) if i not in used and np.hypot(p["x_nm"] - q[0], p["y_nm"] - q[1]) <= 0.5 * p["equivalent_diameter_nm"] + 5), None)
            wrong.append(q) if hit is None else used.add(hit)
        groups = [(BLUE, "o", "found (%d)" % len(used), [(p["x_nm"], p["y_nm"]) for i, p in enumerate(ps) if i in used]),
                  (RED, "s", "missed (%d)" % (len(ps) - len(used)), [(p["x_nm"], p["y_nm"]) for i, p in enumerate(ps) if i not in used]),
                  (ORANGE, "^", "wrong (%d)" % len(wrong), wrong)]
        note = "wanted: size %g to %g nm, aspect %g to %g; F1 %.3f (needs 0.600)" % (*lo, *hi, det["f1"])
    else:
        r = np.array(params["region_nm"]) + [*o, *o]
        box = list(r)
        groups = [(BLUE, "o", "true particles (%d)" % det["true"], [(p["x_nm"], p["y_nm"]) for p in skills._particles(sample, *box)])]
        note = "counted %d, true %d, error %.1f %% (limit 15 %%)" % (det["count"], det["true"], 100 * det["relative_error"])
    u, v = put([(box[0], box[1]), (box[2], box[1]), (box[2], box[3]), (box[0], box[3]), (box[0], box[1])])
    ax[1].plot(u * k, v * k, color="white", lw=1.5)
    for col, mark, name, xy in groups:
        if len(xy):
            u, v = put(xy)
            ax[1].scatter(u * k, v * k, s=42, marker=mark, facecolors="none", edgecolors=col, linewidths=1.3, label=name)
    for x in ax:
        x.set_xlim(0, n * k)
        x.set_ylim(n * k, 0)
    ax[0].set_title("%s, start %d: the skill's own picture" % (NAMES[task], seed))
    ax[1].set_title("%s: %s" % ("PASS" if ok else "FAIL", note))
    ax[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.07), ncols=3)
    f.savefig(OUT / ("%s_start%d.png" % (task, seed)), dpi=110)
    plt.close(f)
    return round(float(s), 2)


NAMES = {"tem_autofocus": "Autofocus", "eucentric_height": "Eucentric height", "center_c2_aperture": "C2 aperture",
         "find_particles": "Find particles", "raster_count": "Raster count"}
SHOWN = {"tem_autofocus": "Top as it starts, bottom after the skill. In focus the coarse grain and the bright rings around the gold particles disappear; only weak dark spots stay.",
         "eucentric_height": "Two pictures on top of each other, flat (red) and tilted by 5° (blue-green). Grey means they agree: the height is right.",
         "center_c2_aperture": "The beam at two intensities, narrow (red) and wide (blue-green), with their centres. When the aperture is centred both crosses meet."}
log = []
with twin.fresh(a.port, "runs/gallery_twin.log"):
    m = skills.connect(a.port)
    for task in a.tasks:
        spec = importlib.util.spec_from_file_location(task, Path(a.folder) / (task + ".py"))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        sheet = []
        for seed in range(a.first_seed, a.first_seed + a.seeds):
            params, truth = skills.prepare(m, task, seed)
            look = {"tem_autofocus": grab, "eucentric_height": tilt_pair, "center_c2_aperture": beam_pair}.get(task)
            if look:
                before = look(m)
                params, truth = skills.prepare(m, task, seed)        # a clean start again after our own pictures
            shots, camera = [], type(m.acquisition)
            original = camera.acquire_camera_image

            def spy(self, *args, **kw):
                r = original(self, *args, **kw)
                shots.append((np.asarray(r.data, float), float(r.metadata.binary_result.pixel_size.x) * 1e9, np.array(centre(m)), len(shots)))
                return r
            camera.acquire_camera_image = spy
            try:
                out = mod.run(m, **params)
            finally:
                camera.acquire_camera_image = original
            ok, det = skills.check(m, task, params, truth, out)
            row = {"task": task, "start": seed, "passed": bool(ok), "images": len(shots), "check": det}
            if look:
                sheet.append((seed, before, look(m), ok, det))
            else:
                row["marks_on_particles"] = overlay(task, seed, shots, params, truth, out, ok, det)
            log.append(row)
            print(json.dumps(row, default=float), flush=True)
        if not sheet:
            continue
        f, ax = plt.subplots(2, len(sheet), figsize=(4.3 * len(sheet), 9.4), constrained_layout=True, squeeze=False)
        for j, (seed, *pair, ok, det) in enumerate(sheet):
            for i, v in enumerate(pair):
                x, px = ax[i, j], v[-1]
                h, word = v[0].shape[0] * px / 2000, "before" if i == 0 else ("after, PASS" if ok else "after, FAIL")
                if task == "tem_autofocus":
                    x.imshow(stretch(v[0]), cmap="gray", extent=[-h, h, -h, h])
                    text = "" if i == 0 else "\n%.0f nm from focus (limit 50)" % abs(det["defocus_nm"])
                else:
                    p, q = stretch(v[0]), stretch(v[1])
                    x.imshow(np.dstack([p, q, q]), extent=[-h, h, -h, h])
                    if task == "eucentric_height":
                        text = "\nheight error %.2f µm%s" % (abs(det["end_um" if i else "start_um"]), " (limit 0.5)" if i else "")
                    else:
                        cs = [(beam_centre(w) - w.shape[0] / 2) * px / 1000 * [1, -1] for w in v[:2]]
                        for c, col in zip(cs, (RED, BLUE)):
                            x.plot(*c, "+", ms=22, mew=2, color=col)
                        x.set_xlim(cs[1][0] - 0.8, cs[1][0] + 0.8)
                        x.set_ylim(cs[1][1] - 0.8, cs[1][1] + 0.8)
                        text = "\nerror %.4f%s" % (det["end" if i else "start"], " (limit 0.01)" if i else "")
                x.set_title("start %d, %s%s" % (seed, word, text))
                x.set_xlabel("µm")
        f.suptitle(NAMES[task], fontsize=16)
        f.savefig(OUT / (task + ".png"), dpi=90)
        plt.close(f)
(OUT / "log.json").write_text(json.dumps(log, indent=1, default=float), encoding="utf-8")
lines = ["# What every skill saw and did", "", "Starts %d to %d, official start and official check. Made by `evaluation/gallery.py`; numbers in `log.json`." % (a.first_seed, a.first_seed + a.seeds - 1), "",
         "| Skill | " + " | ".join("start %d" % s for s in range(a.first_seed, a.first_seed + a.seeds)) + " |", "|---" * (a.seeds + 1) + "|"]
lines += ["| %s | %s |" % (NAMES[t], " | ".join("pass" if r["passed"] else "**FAIL**" for r in log if r["task"] == t)) for t in a.tasks]
for t in a.tasks:
    lines += ["", "## " + NAMES[t], ""]
    if t in SHOWN:
        lines += [SHOWN[t], "", "![](%s.png)" % t]
    else:
        lines += ["Left: the skill's own picture. Right: the same with the true positions from the twin, which the skill never sees. The white box is the area that counts.", ""]
        lines += ["![](%s_start%d.png)\n" % (t, r["start"]) for r in log if r["task"] == t]
(OUT / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
