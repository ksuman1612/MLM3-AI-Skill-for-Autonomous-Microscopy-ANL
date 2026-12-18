**Diagnosis (seed 7, z offset -120 µm)**

- **Dark frames:** far from z = 0 the frames hold only camera noise (mean 3.2 counts, PSR about 7). The lit fraction is relative to the frame's own level, so it read 1.00 on these frames. The skill therefore spent 30+ frames correlating noise.
- **Bright level missed:** light came back at z = 0 (mean about 180,000), 12 µm from the true height. The skill only got there mid-search, using the very small coarse tilt and a 0.5 s exposure. By then it had probably also changed the beam: the call counts show one intensity change that was kept.
- **Static lock:** search 10 read shift (0.00, 0.00) with PSR 252. That is most likely the fixed beam edge, which is visible in the seed 1 frame, possibly with clipped counts. The highest PSR won even though its direction was wrong.
- **Not visible:** the log is cut before search 4 (z = 0 at the original x, y), so I can't confirm exactly why that site failed.

**Changes (the normal 2-frame path keeps its correlation and limits)**

1. An absolute dark check drops a dark site after one frame.
2. If the start Z fails, the search goes first to stage z = 0 with the original x, y, beam and zero tilt, and uses the normal pair there.
3. The beam is spread only if the field is nearly unlit or a reading has failed, and it is reset at every site.
4. Clipped frames are retaken with a shorter exposure.
5. A fallback correlation masks the beam edge and searches only along the known tilt direction, excluding zero shift. A usable reading now beats a higher PSR in the wrong direction.

I have not run this version.

```python
"""Eucentric height from the image shift between two stage tilts; dark-frame aware search for far-off starts."""
import math
import time

import numpy as np
from scipy.ndimage import binary_erosion, binary_fill_holes, gaussian_filter
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Set the stage Z to the eucentric height from the image shift between two small stage tilts.",
         "parameters": {"range_um": 30.0, "coarse_range_um": 250.0, "max_shift_frac": 0.4,
                        "land_um": 10.0, "psr_one_shot": 40.0, "psr_good": 20.0, "psr_min": 12.0,
                        "exposure_s": 0.1, "coarse_exposure_s": 0.5, "dark_counts": 30.0,
                        "max_frames": 60}}

# (row, col) direction in which features move on a positive tilt when the specimen is above eucentric.
UP = np.array([0.103, -0.995])
UP = UP / np.linalg.norm(UP)

# name: (smoothing sigma px, background sigma px, correlation low-pass in cycles/px)
BANDS = {"fine": (1.0, 24.0, 0.15), "masked": (1.0, 24.0, 0.15), "wide": (3.0, 60.0, 0.04)}


class _Cam:
    """Takes frames and correlates them."""

    def __init__(self, m, dark_counts):
        self.m = m
        self.dark_counts = dark_counts
        self.n = 0
        self.t0 = time.time()
        self.pix = None
        self.shape = None
        self.lit = 0.0
        self.dark = False
        self.clip = 0.0
        self.win = None
        self.fr2 = None
        self.strip = None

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
            rr, cc = fr * d.shape[0], fc * d.shape[1]
            along = rr * UP[0] + cc * UP[1]
            across = rr * UP[1] - cc * UP[0]
            # Shifts along the known tilt direction, without the static peak at zero.
            self.strip = (np.abs(across) <= 6.0) & (np.abs(along) >= 2.5)
        frame = {"d": d, "fft": {}}
        self.feature(frame, "fine")
        self.dark = frame["top"] < self.dark_counts
        self.lit = 0.0 if self.dark else frame["lit"]
        top = float(d.max())
        self.clip = 0.0 if self.dark else float(np.mean(d >= 0.9995 * top))
        print("frame %d %-10s mean=%.1f lit=%.2f clip=%.3f%s t=%.1fs"
              % (self.n, label, d.mean(), self.lit, self.clip, " DARK" if self.dark else "",
                 time.time() - self.t0))
        return frame

    def feature(self, frame, band):
        """Flat-fielded, windowed FFT of a frame (cached per band)."""
        if band not in frame["fft"]:
            smooth, back, _ = BANDS[band]
            d = frame["d"]
            if band == "masked":
                flat = self._masked_flat(d, smooth, back)
            else:
                bg = gaussian_filter(d, back)
                top = max(float(np.percentile(bg, 95)), 1e-9)
                mask = bg > 0.25 * top
                if band == "fine":
                    frame["lit"] = float(mask.mean())
                    frame["top"] = top
                flat = np.where(mask, gaussian_filter(d, smooth) / np.maximum(bg, 0.05 * top) - 1.0, 0.0)
            frame["fft"][band] = np.fft.fft2(flat * self.win)
        return frame["fft"][band]

    @staticmethod
    def _masked_flat(d, smooth, back):
        """Flat field inside the lit area only, so that the static beam edge leaves no signal."""
        s = gaussian_filter(d, 4.0)
        m = binary_fill_holes(s > 0.5 * float(np.percentile(s, 95)))
        m = binary_erosion(m, iterations=10, border_value=1).astype(float)
        if m.mean() < 0.02:
            return np.zeros_like(d)
        bg = gaussian_filter(d * m, back) / np.maximum(gaussian_filter(m, back), 1e-3)
        soft = gaussian_filter(m, 4.0) * m
        return np.where(m > 0, gaussian_filter(d, smooth) / np.maximum(bg, 1e-6) - 1.0, 0.0) * soft

    def shift(self, a, b, band):
        """Displacement (row, col) in px of b relative to a, and the peak height in noise units."""
        r = np.conj(self.feature(a, band)) * self.feature(b, band)
        r = r / (np.abs(r) + 1e-12)
        c = np.real(np.fft.ifft2(r * np.exp(-self.fr2 / (2 * BANDS[band][2] ** 2))))
        med = float(np.median(c))
        z = (c - med) / (1.4826 * float(np.median(np.abs(c - med))) + 1e-15)
        return _peak(z, self.strip if band == "masked" else None)

    @property
    def field(self):
        return self.pix * min(self.shape)


def _peak(z, allowed=None):
    n = z.shape
    zz = z if allowed is None else np.where(allowed, z, -np.inf)
    i, j = np.unravel_index(int(np.argmax(zz)), n)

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
    cam.lit = best[0]
    cam.dark = False
    print("beam spread: intensity %.4f -> %.4f, lit %.2f" % (i0, best[1], best[0]))
    return best[2]


def run(microscope, range_um=30.0, coarse_range_um=250.0, max_shift_frac=0.4, land_um=10.0,
        psr_one_shot=40.0, psr_good=20.0, psr_min=12.0, exposure_s=0.1, coarse_exposure_s=0.5,
        dark_counts=30.0, max_frames=60, **_):
    m = microscope
    stage = m.specimen.stage
    cam = _Cam(m, dark_counts)
    out = {"status": "started", "path": None, "sites": [], "measurements": []}
    intensity0 = float(m.optics.intensity)
    start = stage.position
    x0, y0, z0 = float(start.x), float(start.y), float(start.z)
    z_final = z0
    relocated = False
    land = land_um * 1e-6
    state = {"dark": False, "lit": 1.0, "beam_changed": False}

    def usable(r):
        return r is not None and r["psr"] >= psr_min and abs(r["cos"]) > 0.95

    def one_shot(r):
        return (r is not None and r["psr"] >= psr_one_shot and abs(r["cos"]) > 0.98
                and 1.5e-6 <= abs(r["h"]) <= 22e-6)

    def measure(rng_um, label, exposure, bands=("fine", "masked"), spread=False):
        """Frame at the current tilt, small tilt up, second frame: signed height error at the current Z."""
        a_ref = float(stage.position.a)
        f0 = cam.grab(label + "-a", exposure)
        state["dark"], state["lit"] = cam.dark, cam.lit
        if cam.dark:
            return None
        if cam.lit < 0.25 or (spread and cam.lit < 0.6):
            state["beam_changed"] = True
            f0 = _spread_beam(m, cam, f0, exposure)
        while cam.clip > 0.02 and exposure > 0.01:
            exposure /= 5.0
            print("clipped frame: exposure -> %.3f s" % exposure)
            f0 = cam.grab(label + "-a", exposure)
        step = math.asin(min(max_shift_frac * cam.field / (rng_um * 1e-6), 0.05))
        p = _step_tilt(stage, a_ref, step)
        ds = math.sin(float(p.a)) - math.sin(a_ref)
        if abs(ds) < 2e-4:
            print("%s: tilt not reached (%.4f -> %.4f deg)"
                  % (label, math.degrees(a_ref), math.degrees(float(p.a))))
            return None
        f1 = cam.grab(label + "-b", exposure)
        if cam.dark:
            print("%s: second frame is dark" % label)
            return None
        best = None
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
            if usable(r):
                return r
            if best is None or psr > best["psr"]:
                best = r
        return best

    def land_and_confirm(r):
        """Go `land` away from the estimated eucentric height (strong contrast) and measure precisely there.

        The reading must come out near the landing offset, which confirms size and sign of the estimate.
        Returns the final Z, or None."""
        trials = [(1.0, land)]
        if r["psr"] >= psr_good:
            trials.append((-1.0, land))
        trials.append((1.0, -land))
        for sg, off in trials:
            target = r["z"] - sg * r["h"] + off
            try:
                _z_to(stage, target)
                q = measure(range_um, "land%+d%+d" % (int(sg), int(math.copysign(1, off))), exposure_s)
            except Exception as e:
                print("landing at z=%.1f um failed: %s" % (target * 1e6, e))
                continue
            if (q is not None and q["psr"] >= psr_good and abs(q["cos"]) > 0.95
                    and abs(q["h"] - off) < 0.8 * land):
                if sg < 0:
                    out["sign_flipped"] = True
                return q["z"] - q["h"]
            print("landing not confirmed (sign %+d, offset %+.0f um)" % (int(sg), off * 1e6))
        return None

    def attempt(label, z_site):
        """Normal pair, then very small tilt, at the current place. Returns (final Z or None, how)."""
        for spread in (False, True):
            r = measure(range_um, label, exposure_s, spread=spread)
            if state["dark"]:
                return None, "dark"
            lit = state["lit"]
            if one_shot(r):
                return r["z"] - r["h"], "one_shot"
            if usable(r):
                print("unusual reading: confirming it")
                found = land_and_confirm(r)
                if found is not None:
                    return found, "confirmed_pair"
                _z_to(stage, z_site)
            print("no trusted normal pair: very small tilt")
            r = measure(coarse_range_um, label + "-c", coarse_exposure_s, ("fine", "masked", "wide"),
                        spread=spread)
            if usable(r):
                found = land_and_confirm(r)
                if found is not None:
                    return found, "coarse"
                _z_to(stage, z_site)
            if lit >= 0.6 or state["beam_changed"]:
                break
            print("field only %.2f lit: again with a spread beam" % lit)
        return None, "no_match"

    def search_sites():
        """(z in m, dx in um, dy in um): stage zero first, then around the start height."""
        sites = []
        if abs(z0) > 3e-6:
            sites += [(0.0, 0.0, 0.0)]
        sites += [(z0 + 10e-6, 0.0, 0.0)]
        if abs(z0) > 3e-6:
            sites += [(10e-6, 0.0, 0.0), (0.0, 1.5, 0.0), (0.0, 0.0, 1.5)]
        sites += [(z0 + 10e-6, 1.5, 0.0), (z0 + 10e-6, 0.0, 1.5), (z0 + 10e-6, -1.5, -1.5)]
        sites += [(z * 1e-6, 0.0, 0.0) for z in (25, -25, 50, -50)]
        s = -1.0 if z0 > 0 else 1.0
        zs = [60 * s, 120 * s, -60 * s, 180 * s, -120 * s, -180 * s]
        sites += [(z0 + z * 1e-6, 0.0, 0.0) for z in zs]
        sites += [(z0 + z * 1e-6, 1.5, 1.5) for z in zs]
        seen, res = set(), []
        for z, dx, dy in sites:
            key = (round(z * 1e6), dx, dy)
            if key not in seen:
                seen.add(key)
                res.append((z, dx, dy))
        return res

    try:
        if abs(float(start.a)) > math.radians(0.05):
            _tilt_to(stage, 0.0)

        # 1. Start position. Normal case: one tilt pair, one Z move.
        found, how = None, "error"
        try:
            found, how = attempt("pair", z0)
        except Exception as e:
            print("first measurement failed:", e)
        out["sites"].append("start z=%.0f lit=%.2f: %s" % (z0 * 1e6, state["lit"], how))
        if found is not None:
            out["path"] = how

        # 2. Search: dark at this height, near focus (weak contrast), or an empty area.
        if found is None:
            at_xy = (0.0, 0.0)
            for k, (z, dx, dy) in enumerate(search_sites()):
                if cam.n >= max_frames:
                    print("frame limit reached")
                    break
                print("search %d: z=%.0f um, dx=%.1f, dy=%.1f um" % (k, z * 1e6, dx, dy))
                how = "error"
                try:
                    if state["beam_changed"]:
                        m.optics.intensity = intensity0
                        state["beam_changed"] = False
                    if (dx, dy) != at_xy:
                        relocated = True
                        stage.absolute_move(StagePosition(x=x0 + dx * 1e-6, y=y0 + dy * 1e-6))
                        at_xy = (dx, dy)
                    p = _z_to(stage, z)
                    if abs(float(p.a)) > math.radians(0.2):
                        _tilt_to(stage, 0.0)
                    found, how = attempt("s%d" % k, z)
                except Exception as e:
                    print("search step failed:", e)
                out["sites"].append("s%d z=%.0f dx=%.1f dy=%.1f lit=%.2f: %s"
                                    % (k, z * 1e6, dx, dy, state["lit"], how))
                if found is not None:
                    out["path"] = "search%d_%s" % (k, how)
                    break

        if found is None:
            out["status"] = "no_reliable_measurement"
            print("no reliable measurement: Z goes back to the start value")
            return out
        z_final = found
        out["status"] = "ok"
        return out

    finally:
        # 3. Final Z with tilt 0; restore everything that is not the result.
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
        print("sites: " + " | ".join(out["sites"]))
        print("final: z=%.3f um (start %.3f), tilt=%.4f deg, frames=%d, %.1fs, path=%s, status=%s"
              % (out["z_final_um"], out["z_start_um"], out["tilt_final_deg"], cam.n,
                 out["elapsed_s"], out["path"], out["status"]))
```