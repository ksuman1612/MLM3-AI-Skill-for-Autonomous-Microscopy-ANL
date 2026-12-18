Repair the skill for the task `eucentric_height`. This is iteration 3.

## Attempts so far

- v001: train 3/3, holdout 3/3, stress 6/12, mean final error 0.04153, mean 4.2 s - stress 6/12
    change made: **Plan (first version, not run yet)**
- v002: train 3/3, holdout 3/3, stress 11/12, mean final error 0.04815, mean 2.8 s - stress 11/12
    change made: **Diagnosis**



## The version just tested (v002)

```python
"""Eucentric height from the image shift between two stage tilts; small-tilt coarse stage for large errors."""
import math
import time

import numpy as np
from scipy.ndimage import gaussian_filter
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Set the stage Z to the eucentric height from the image shift between two small stage tilts.",
         "parameters": {"range_um": 30.0, "coarse_range_um": 250.0, "max_shift_frac": 0.4,
                        "land_um": 10.0, "psr_one_shot": 40.0, "psr_good": 20.0, "psr_min": 12.0,
                        "exposure_s": 0.1, "coarse_exposure_s": 0.5, "max_frames": 60}}

# (row, col) direction in which features move on a positive tilt when the specimen is above eucentric.
UP = np.array([0.103, -0.995])
UP = UP / np.linalg.norm(UP)

# name: (smoothing sigma px, background sigma px, correlation low-pass in cycles/px)
BANDS = {"fine": (1.0, 24.0, 0.15), "wide": (3.0, 60.0, 0.04)}


class _Cam:
    """Takes frames and correlates them."""

    def __init__(self, m):
        self.m = m
        self.n = 0
        self.t0 = time.time()
        self.pix = None
        self.shape = None
        self.lit = None
        self.win = None
        self.fr2 = None

    def grab(self, label, exposure):
        img = self.m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, exposure)
        d = np.asarray(img.data).astype(float)
        self.pix = float(img.metadata.binary_result.pixel_size.x)
        self.n += 1
        if self.shape != d.shape:
            self.shape = d.shape
            self.win = np.outer(np.hanning(d.shape[0]), np.hanning(d.shape[1]))
            fr = np.fft.fftfreq(d.shape[0])[:, None]
            fc = np.fft.fftfreq(d.shape[1])[None, :]
            self.fr2 = fr ** 2 + fc ** 2
        frame = {"d": d, "fft": {}}
        self.feature(frame, "fine")
        self.lit = frame["lit"]
        print("frame %d %-10s mean=%.1f lit=%.2f t=%.1fs"
              % (self.n, label, d.mean(), self.lit, time.time() - self.t0))
        return frame

    def feature(self, frame, band):
        """Flat-fielded, windowed FFT of a frame (cached per band)."""
        if band not in frame["fft"]:
            smooth, back, _ = BANDS[band]
            d = frame["d"]
            bg = gaussian_filter(d, back)
            top = max(float(np.percentile(bg, 95)), 1e-9)
            mask = bg > 0.25 * top
            if band == "fine":
                frame["lit"] = float(mask.mean())
            flat = np.where(mask, gaussian_filter(d, smooth) / np.maximum(bg, 0.05 * top) - 1.0, 0.0)
            frame["fft"][band] = np.fft.fft2(flat * self.win)
        return frame["fft"][band]

    def shift(self, a, b, band):
        """Displacement (row, col) in px of b relative to a, and the peak height in noise units."""
        r = np.conj(self.feature(a, band)) * self.feature(b, band)
        r = r / (np.abs(r) + 1e-12)
        c = np.real(np.fft.ifft2(r * np.exp(-self.fr2 / (2 * BANDS[band][2] ** 2))))
        med = float(np.median(c))
        z = (c - med) / (1.4826 * float(np.median(np.abs(c - med))) + 1e-15)
        return _peak(z)

    @property
    def field(self):
        return self.pix * min(self.shape)


def _peak(z):
    n = z.shape
    i, j = np.unravel_index(int(np.argmax(z)), n)

    def sub(a, b, c):
        den = a - 2 * b + c
        return float(np.clip(0.5 * (a - c) / den, -0.5, 0.5)) if den < 0 else 0.0

    p = float(z[i, j])
    s = np.array([i + sub(z[(i - 1) % n[0], j], p, z[(i + 1) % n[0], j]),
                  j + sub(z[i, (j - 1) % n[1]], p, z[i, (j + 1) % n[1]])], dtype=float)
    for k in (0, 1):
        if s[k] > n[k] / 2:
            s[k] -= n[k]
    return s, p


def _tilt_to(stage, a, tol=math.radians(0.03)):
    """Tilt, read back, and repeat if the stage stopped well short."""
    p = None
    for _ in range(3):
        stage.absolute_move(StagePosition(a=float(a)))
        p = stage.position
        if abs(p.a - a) <= tol:
            break
    return p


def _step_tilt(stage, a_ref, step):
    """Tilt up by about `step` from the read-back value a_ref; push on if backlash ate the step."""
    target = a_ref + step
    p = None
    for _ in range(5):
        stage.absolute_move(StagePosition(a=float(target)))
        p = stage.position
        done = float(p.a) - a_ref
        if done >= 0.6 * step:
            break
        target += step - done
    return p


def _z_to(stage, z, tol=5e-8):
    p = None
    for _ in range(3):
        stage.absolute_move(StagePosition(z=float(z)))
        p = stage.position
        if abs(p.z - z) <= tol:
            break
    return p


def _signed_height(shift, pix, ds):
    """Height error (m) and the cosine between the shift and the expected direction."""
    mag = float(np.linalg.norm(shift))
    proj = float(np.dot(shift, UP))
    cos = proj / mag if mag > 1e-9 else 0.0
    return (1.0 if proj >= 0 else -1.0) * mag * pix / ds, cos


def _spread_beam(m, cam, f0, exposure):
    """Only for a poorly lit field: try a few C2 settings and keep the one lighting most of the field."""
    i0 = float(m.optics.intensity)
    best = (cam.lit, i0, f0)
    for d in (0.01, -0.01, 0.025, -0.025, 0.05, -0.05):
        try:
            m.optics.intensity = i0 + d
            f = cam.grab("I%+.3f" % d, exposure)
        except Exception as e:
            print("intensity step failed:", e)
            continue
        if cam.lit > best[0]:
            best = (cam.lit, i0 + d, f)
        if cam.lit > 0.9:
            break
    m.optics.intensity = best[1]
    print("beam spread: intensity %.4f -> %.4f, lit %.2f" % (i0, best[1], best[0]))
    return best[2]


def run(microscope, range_um=30.0, coarse_range_um=250.0, max_shift_frac=0.4, land_um=10.0,
        psr_one_shot=40.0, psr_good=20.0, psr_min=12.0, exposure_s=0.1, coarse_exposure_s=0.5,
        max_frames=60, **_):
    m = microscope
    stage = m.specimen.stage
    cam = _Cam(m)
    out = {"status": "started", "path": None, "measurements": []}
    intensity0 = float(m.optics.intensity)
    start = stage.position
    x0, y0, z0 = float(start.x), float(start.y), float(start.z)
    z_final = z0
    relocated = False
    land = land_um * 1e-6

    def measure(rng_um, label, exposure, bands=("fine",)):
        """Frame at the current tilt, small tilt up, second frame: signed height error at the current Z."""
        a_ref = float(stage.position.a)
        f0 = cam.grab(label + "-a", exposure)
        if cam.lit < 0.6:
            f0 = _spread_beam(m, cam, f0, exposure)
        step = math.asin(min(max_shift_frac * cam.field / (rng_um * 1e-6), 0.05))
        p = _step_tilt(stage, a_ref, step)
        ds = math.sin(float(p.a)) - math.sin(a_ref)
        if abs(ds) < 2e-4:
            print("%s: tilt not reached (%.4f -> %.4f deg)"
                  % (label, math.degrees(a_ref), math.degrees(float(p.a))))
            return None
        f1 = cam.grab(label + "-b", exposure)
        res = None
        for band in bands:
            s, psr = cam.shift(f0, f1, band)
            h, cos = _signed_height(s, cam.pix, ds)
            rec = {"label": label, "band": band, "shift_px": [float(s[0]), float(s[1])], "psr": psr,
                   "cos": cos, "h_um": h * 1e6, "tilt_ref_deg": math.degrees(a_ref),
                   "tilt_deg": math.degrees(float(p.a)), "z_um": float(p.z) * 1e6,
                   "pixel_nm": cam.pix * 1e9}
            out["measurements"].append(rec)
            print("%s/%s: shift=(%.2f, %.2f)px psr=%.1f cos=%.4f tilt %.4f->%.4f z=%.2f h=%.3f um"
                  % (label, band, s[0], s[1], psr, cos, rec["tilt_ref_deg"], rec["tilt_deg"],
                     rec["z_um"], h * 1e6))
            r = {"h": h, "cos": cos, "psr": psr, "z": float(p.z)}
            if res is None or r["psr"] > res["psr"]:
                res = r
            if res["psr"] >= psr_min and abs(res["cos"]) > 0.95:
                break
        return res

    def usable(r):
        return r is not None and r["psr"] >= psr_min and abs(r["cos"]) > 0.95

    def land_and_confirm(r):
        """Go `land` above the estimated eucentric height (strong contrast) and measure precisely there.

        The reading must come out near +land, which confirms both size and sign of the estimate.
        Returns the final Z, or None."""
        signs = (1.0, -1.0) if r["psr"] >= psr_good else (1.0,)
        for sg in signs:
            target = r["z"] - sg * r["h"] + land
            try:
                _z_to(stage, target)
                q = measure(range_um, "land" if sg > 0 else "land-flip", exposure_s)
            except Exception as e:
                print("landing at z=%.1f um failed: %s" % (target * 1e6, e))
                continue
            if (q is not None and q["psr"] >= psr_good and abs(q["cos"]) > 0.95
                    and abs(q["h"] - land) < 0.8 * land):
                if sg < 0:
                    out["sign_flipped"] = True
                return q["z"] - q["h"]
            print("landing not confirmed (sign %+d)" % int(sg))
        return None

    def coarse(label):
        """Very small tilt: keeps the image in the field even for errors of a few hundred um."""
        r = measure(coarse_range_um, label, coarse_exposure_s, ("fine", "wide"))
        return land_and_confirm(r) if usable(r) else None

    try:
        if abs(float(start.a)) > math.radians(0.05):
            _tilt_to(stage, 0.0)

        # 1. Normal case: one tilt pair, one Z move.
        r = measure(range_um, "pair", exposure_s)
        if (r is not None and r["psr"] >= psr_one_shot and abs(r["cos"]) > 0.98
                and 1.5e-6 <= abs(r["h"]) <= 22e-6):
            z_final = r["z"] - r["h"]
            out["path"] = "one_shot"
            out["status"] = "ok"
            return out

        # 2. Readable but unusual pair: confirm it at a Z with strong contrast.
        found = None
        if usable(r):
            print("unusual first reading: confirming it")
            found = land_and_confirm(r)
            if found is not None:
                out["path"] = "confirmed_pair"

        # 3. No overlap at the normal tilt: the error may be large, so use a much smaller tilt.
        if found is None:
            print("no trusted first reading: coarse pair with a very small tilt")
            _z_to(stage, z0)
            found = coarse("coarse")
            if found is not None:
                out["path"] = "coarse"

        # 4. Search: near focus (weak contrast), empty area, or too blurred to correlate.
        if found is None:
            s = -1.0 if z0 > 0 else 1.0
            zs = [60 * s, 120 * s, -60 * s, 180 * s, -120 * s, -180 * s]
            plan = [(10.0, 0.0, 0.0), (10.0, 1.5, 0.0), (10.0, 0.0, 1.5)]
            plan += [(z, 0.0, 0.0) for z in zs] + [(z, 1.5, 1.5) for z in zs]
            for k, (dz, dx, dy) in enumerate(plan):
                if cam.n >= max_frames:
                    print("frame limit reached")
                    break
                print("search %d: dz=%+.0f um, dx=%.1f, dy=%.1f um" % (k, dz, dx, dy))
                try:
                    if dx or dy or relocated:
                        relocated = True
                        stage.absolute_move(StagePosition(x=x0 + dx * 1e-6, y=y0 + dy * 1e-6))
                    _z_to(stage, z0 + dz * 1e-6)
                    if float(stage.position.a) > math.radians(3.0):
                        _tilt_to(stage, 0.0)
                    found = coarse("search%d" % k)
                except Exception as e:
                    print("search step failed:", e)
                    continue
                if found is not None:
                    out["path"] = "search%d" % k
                    break

        if found is None:
            out["status"] = "no_reliable_measurement"
            print("no reliable measurement: Z goes back to the start value")
            return out
        z_final = found
        out["status"] = "ok"
        return out

    finally:
        # 5. Final Z with tilt 0; restore everything that is not the result.
        try:
            if abs(float(m.optics.intensity) - intensity0) > 1e-6:
                m.optics.intensity = intensity0
        except Exception as e:
            print("intensity restore failed:", e)
        if relocated:
            stage.absolute_move(StagePosition(x=x0, y=y0, z=float(z_final), a=0.0))
        else:
            stage.absolute_move(StagePosition(z=float(z_final), a=0.0))
        p = stage.position
        if abs(p.a) > math.radians(0.03):
            p = _tilt_to(stage, 0.0)
        if abs(p.z - z_final) > 5e-8:
            p = _z_to(stage, z_final)
        out["height_error_um"] = (z0 - z_final) * 1e6
        out["z_start_um"] = z0 * 1e6
        out["z_final_um"] = float(p.z) * 1e6
        out["tilt_final_deg"] = math.degrees(float(p.a))
        out["relocated"] = relocated
        out["frames"] = cam.n
        out["elapsed_s"] = time.time() - cam.t0
        print("final: z=%.3f um (start %.3f), tilt=%.4f deg, frames=%d, %.1fs, path=%s, status=%s"
              % (out["z_final_um"], out["z_start_um"], out["tilt_final_deg"], cam.n,
                 out["elapsed_s"], out["path"], out["status"]))

```

## What happened

### seed 1: PASS in 3.2 s
check (ground truth): {"start_um": 14.798747162218206, "end_um": 0.09147512615317765}
returned: {"status": "ok", "path": "one_shot", "measurements": [{"label": "pair", "band": "fine", "shift_px": [10.406335989408397, -99.86089445939916], "psr": 203.22864771968543, "cos": 0.9999997665097539, "h_um": 14.707272036065028, "tilt_ref_deg": 0.0, "tilt_deg": 0.467452883749854, "z_um": 0.0, "pixel_nm": 1.19509298}], "height_error_um": 14.707272036065028, "z_start_um": 0.0, "z_final_um": -14.707272036065028, "tilt_final_deg": 0.0, "relocated": false, "frames": 2, "elapsed_s": 3.308941125869751}

### seed 2: PASS in 2.7 s
check (ground truth): {"start_um": -6.078914064634592, "end_um": 0.046294177490342925}
returned: {"status": "ok", "path": "one_shot", "measurements": [{"label": "pair", "band": "fine", "shift_px": [-4.184069569465976, 41.60489504778102], "psr": 337.63923632223685, "cos": -0.9999957355911699, "h_um": -6.125208242124935, "tilt_ref_deg": 0.0, "tilt_deg": 0.467452883749854, "z_um": 0.0, "pixel_nm": 1.19509298}], "height_error_um": -6.125208242124935, "z_start_um": 0.0, "z_final_um": 6.125208242124935, "tilt_final_deg": 0.0, "relocated": false, "frames": 2, "elapsed_s": 2.787691116333008}

### seed 3: PASS in 2.5 s
check (ground truth): {"start_um": 10.420811523101293, "end_um": 0.006686186637649527}
returned: {"status": "ok", "path": "one_shot", "measurements": [{"label": "pair", "band": "fine", "shift_px": [7.4496994469998565, -70.7023692366887], "psr": 190.47725068013938, "cos": 0.9999983264723277, "h_um": 10.414125336463643, "tilt_ref_deg": 0.0, "tilt_deg": 0.467452883749854, "z_um": 0.0, "pixel_nm": 1.19509298}], "height_error_um": 10.414125336463643, "z_start_um": 0.0, "z_final_um": -10.414125336463643, "tilt_final_deg": 0.0, "relocated": false, "frames": 2, "elapsed_s": 2.5470149517059326}

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 2.2 s

### stress cases (harder starts): 11/12 passed; the failures:

### seed 7 (stress case {"seed": 7, "z_offset_um": -120}): FAIL in 37.7 s
check (ground truth): {"start_um": -132.17523868996648, "end_um": -132.17523868996648}
returned: {"status": "no_reliable_measurement", "path": null, "measurements": [{"label": "pair", "band": "fine", "shift_px": [-41.07360060823669, 52.49586657176284], "psr": 6.840555299661337, "cos": -0.8468424429934885, "h_um": -9.763880467518998, "tilt_ref_deg": 0.0, "tilt_deg": 0.467452883749854, "z_um": -119.99999999999997, "pixel_nm": 1.19509298}, {"label": "coarse", "band": "fine", "shift_px": [-8.625352636307923, -80.887231305944], "psr": 6.929847381602354, "cos": 0.9781593403145888, "h_um": 99.30278665321805, "tilt_ref_deg": 0.467452883749854, "tilt_deg": 0.5235466164649083, "z_um": -119.99999999
log (skill's prints, tail):
```
...
m
search 8: dz=-180 um, dx=0.0, dy=0.0 um
frame 22 search8-a  mean=3.2 lit=1.00 t=22.6s
frame 23 search8-b  mean=3.2 lit=1.00 t=23.8s
search8/fine: shift=(61.05, 5.09)px psr=7.0 cos=0.0199 tilt 0.9723->1.0284 z=-300.00 h=74.791 um
search8/wide: shift=(-20.03, 8.42)px psr=6.8 cos=-0.4804 tilt 0.9723->1.0284 z=-300.00 h=-26.534 um
search 9: dz=+60 um, dx=1.5, dy=1.5 um
frame 24 search9-a  mean=3.2 lit=1.00 t=25.1s
frame 25 search9-b  mean=3.2 lit=1.00 t=26.0s
search9/fine: shift=(56.52, -29.93)px psr=7.2 cos=0.5565 tilt 1.0284->1.0845 z=-60.00 h=78.089 um
search9/wide: shift=(-43.11, -4.13)px psr=5.0 cos=-0.0076 tilt 1.0284->1.0845 z=-60.00 h=-52.875 um
search 10: dz=+120 um, dx=1.5, dy=1.5 um
frame 26 search10-a mean=180155.0 lit=0.71 t=27.2s
frame 27 search10-b mean=180185.1 lit=0.71 t=28.0s
search10/fine: shift=(0.00, 0.00)px psr=252.5 cos=-0.6382 tilt 1.0845->1.1406 z=0.00 h=-0.001 um
search10/wide: shift=(-1.20, 0.66)px psr=118.0 cos=-0.5679 tilt 1.0845->1.1406 z=0.00 h=-1.667 um
search 11: dz=-60 um, dx=1.5, dy=1.5 um
frame 28 search11-a mean=3.2 lit=1.00 t=29.2s
frame 29 search11-b mean=3.2 lit=1.00 t=30.1s
search11/fine: shift=(-42.08, -41.74)px psr=6.9 cos=0.6274 tilt 1.1406->1.1967 z=-180.00 h=72.370 um
search11/wide: shift=(108.11, -21.86)px psr=6.3 cos=0.2981 tilt 1.1406->1.1967 z=-180.00 h=134.670 um
search 12: dz=+180 um, dx=1.5, dy=1.5 um
frame 30 search12-a mean=3.2 lit=1.00 t=31.2s
frame 31 search12-b mean=3.2 lit=1.00 t=32.0s
search12/fine: shift=(-2.59, 8.85)px psr=7.2 cos=-0.9836 tilt 1.1967->1.2528 z=60.00 h=-11.256 um
search12/wide: shift=(-86.76, -8.99)px psr=5.7 cos=0.0001 tilt 1.1967->1.2528 z=60.00 h=106.497 um
search 13: dz=-120 um, dx=1.5, dy=1.5 um
frame 32 search13-a mean=3.2 lit=1.00 t=33.4s
frame 33 search13-b mean=3.2 lit=1.00 t=34.3s
search13/fine: shift=(3.83, 6.79)px psr=7.3 cos=-0.8159 tilt 1.2528->1.3089 z=-240.00 h=-9.515 um
search13/wide: shift=(11.39, 28.32)px psr=5.5 cos=-0.8844 tilt 1.2528->1.3089 z=-240.00 h=-37.276 um
search 14: dz=-180 um, dx=1.5, dy=1.5 um
frame 34 search14-a mean=3.2 lit=1.00 t=35.8s
frame 35 search14-b mean=3.2 lit=1.00 t=37.0s
search14/fine: shift=(-17.04, -34.36)px psr=7.8 cos=0.8453 tilt 1.3089->1.3650 z=-300.00 h=46.827 um
search14/wide: shift=(49.76, -10.40)px psr=6.2 cos=0.3043 tilt 1.3089->1.3650 z=-300.00 h=62.072 um
no reliable measurement: Z goes back to the start value
final: z=-120.000 um (start -120.000), tilt=0.0000 deg, frames=35, 37.7s, path=None, status=no_reliable_measurement
```
microscope calls: 158 total, 35 frames; most used: get m.specimen.stage.position x68 (5.08s), call m.specimen.stage.absolute_move x49 (5.85s), call m.acquisition.acquire_camera_image x35 (22.95s), get m.optics.intensity x3 (0.14s), set m.optics.intensity x3 (0.15s)
last calls:
```
call m.specimen.stage.absolute_move(StagePosition(x=1.986681e-06, y=3.081216)  [0.11s]
call m.specimen.stage.absolute_move(StagePosition(z=-0.0003))  [0.10s]
get  m.specimen.stage.position  [0.05s]
get  m.specimen.stage.position  [0.09s]
get  m.specimen.stage.position  [0.14s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.85s]
call m.specimen.stage.absolute_move(StagePosition(a=0.023822917))  [0.13s]
get  m.specimen.stage.position  [0.04s]
call m.acquisition.acquire_camera_image('BM-Ceta', 512, 0.5)  [0.96s]
get  m.optics.intensity  [0.04s]
set  m.optics.intensity = 0.457138  [0.05s]
call m.specimen.stage.absolute_move(StagePosition(x=4.8668096e-07, y=1.58121)  [0.14s]
get  m.specimen.stage.position  [0.06s]
call m.specimen.stage.absolute_move(StagePosition(a=0))  [0.26s]
get  m.specimen.stage.position  [0.03s]
```

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]