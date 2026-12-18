**Plan (first version, not run yet)**

- **Measure:** take one frame at tilt 0 and one at a small tilt, about 0.47° at 100 kx. The tilt is computed from the field width so that a 30 µm error moves the image only 0.4 of the field, which prevents wrap-round. Phase correlation gives the shift, and the stage readback gives the real tilts.
- **Convert:** |dz| = shift × pixel size / (sin a1 − sin a0). The sign comes from the known shift direction in the lessons, (row, col) = (0.103, −0.995) for a specimen above eucentric.
- **Check the sign at run time:** the lessons don't define the shift convention unambiguously, and a flipped sign would double the error. I therefore move Z while still tilted and take a third frame. Compared with the tilt-0 frame, the shift must be about 0 if the sign is right, or about 2× the first shift if it is wrong. I compare the correlation strength at those two places only.
- **If that is unclear** (for example, Z changed the focus), take a fourth frame at tilt 0 and the new Z, then test the same-height pair.
- **Avoid making things worse:** sub-pixel residuals are logged but never "corrected", because that doubled the error in earlier runs. Z is not moved without a credible correlation peak.
- **Weak view, poor lighting or a suspiciously small reading:** move to a nearby area, adjust the beam spread, or repeat at a larger tilt.
- **Stop:** return the tilt to 0, read Z back, and re-issue the move only if it missed. The normal path is 3 frames. If the sign check agrees on every seed, the third frame can be dropped.

```python
"""Eucentric height from the image shift between two stage tilts, with a run-time check of the sign."""
import math
import time

import numpy as np
from scipy.ndimage import gaussian_filter
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Set the stage Z to the eucentric height from the image shift between two small stage tilts.",
         "parameters": {"range_um": 30.0, "max_shift_frac": 0.4, "psr_good": 20.0, "psr_min": 9.0,
                        "exposure_s": 0.1}}

# (row, col) direction in which features move on a positive tilt when the specimen is above eucentric.
# Used as the first guess of the sign only; the sign is tested after the Z move.
UP = np.array([0.103, -0.995])
UP = UP / np.linalg.norm(UP)


class _Cam:
    """Takes frames and turns them into flat-fielded, windowed FFTs."""

    def __init__(self, m, exposure):
        self.m, self.exposure = m, exposure
        self.n = 0
        self.t0 = time.time()
        self.pix = None
        self.shape = None
        self.lit = None
        self.win = None
        self.lowpass = None

    def grab(self, label):
        img = self.m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, self.exposure)
        d = np.asarray(img.data).astype(float)
        self.pix = float(img.metadata.binary_result.pixel_size.x)
        self.n += 1
        if self.shape != d.shape:
            self.shape = d.shape
            self.win = np.outer(np.hanning(d.shape[0]), np.hanning(d.shape[1]))
            fr = np.fft.fftfreq(d.shape[0])[:, None]
            fc = np.fft.fftfreq(d.shape[1])[None, :]
            self.lowpass = np.exp(-(fr ** 2 + fc ** 2) / (2 * 0.15 ** 2))
        bg = gaussian_filter(d, 24)
        top = max(float(np.percentile(bg, 95)), 1e-9)
        mask = bg > 0.25 * top
        self.lit = float(mask.mean())
        flat = np.where(mask, gaussian_filter(d, 1.0) / np.maximum(bg, 0.05 * top) - 1.0, 0.0)
        print("frame %d %-12s mean=%.1f lit=%.2f t=%.1fs"
              % (self.n, label, d.mean(), self.lit, time.time() - self.t0))
        return np.fft.fft2(flat * self.win)

    @property
    def field(self):
        return self.pix * min(self.shape)


def _zmap(cam, fa, fb):
    """Whitened correlation in units of its noise; the peak sits at the displacement of b relative to a."""
    r = np.conj(fa) * fb
    r = r / (np.abs(r) + 1e-12)
    c = np.real(np.fft.ifft2(r * cam.lowpass))
    med = float(np.median(c))
    sig = 1.4826 * float(np.median(np.abs(c - med))) + 1e-15
    return (c - med) / sig


def _peak(z):
    """Global peak: displacement (row, col) in px with sub-pixel fit, and its height in noise units."""
    n = z.shape
    i, j = np.unravel_index(int(np.argmax(z)), n)

    def sub(a, b, c):
        den = a - 2 * b + c
        return float(np.clip(0.5 * (a - c) / den, -0.5, 0.5)) if den < 0 else 0.0

    p = float(z[i, j])
    di = sub(z[(i - 1) % n[0], j], p, z[(i + 1) % n[0], j])
    dj = sub(z[i, (j - 1) % n[1]], p, z[i, (j + 1) % n[1]])
    s = np.array([i + di, j + dj], dtype=float)
    for k in (0, 1):
        if s[k] > n[k] / 2:
            s[k] -= n[k]
    return s, p


def _near(z, centre, radius):
    """Highest correlation within `radius` px of an expected displacement."""
    r = int(math.ceil(radius))
    ci, cj = int(round(centre[0])), int(round(centre[1]))
    best = -1e9
    for di in range(-r, r + 1):
        for dj in range(-r, r + 1):
            if di * di + dj * dj <= radius * radius:
                best = max(best, float(z[(ci + di) % z.shape[0], (cj + dj) % z.shape[1]]))
    return best


def _tilt_to(stage, a, tol=math.radians(0.03)):
    """Tilt, read back, and repeat once if the stage stopped well short."""
    p = None
    for _ in range(2):
        stage.absolute_move(StagePosition(a=float(a)))
        p = stage.position
        if abs(p.a - a) <= tol:
            break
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


def _spread_beam(m, cam, f0):
    """Only for a poorly lit field: try a few C2 settings and keep the one lighting most of the field."""
    i0 = float(m.optics.intensity)
    best = (cam.lit, i0, f0)
    for d in (0.01, -0.01, 0.025, -0.025, 0.05, -0.05):
        try:
            m.optics.intensity = i0 + d
            f = cam.grab("I%+.3f" % d)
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


def run(microscope, range_um=30.0, max_shift_frac=0.4, psr_good=20.0, psr_min=9.0, exposure_s=0.1, **_):
    m = microscope
    stage = m.specimen.stage
    cam = _Cam(m, exposure_s)
    out = {"status": "started", "measurements": [], "z_moves_um": []}
    intensity0 = float(m.optics.intensity)
    start = stage.position
    x0, y0, z0 = float(start.x), float(start.y), float(start.z)
    z_final = z0
    relocated = False

    def tilt_for(rng_um):
        s = max_shift_frac * cam.field / (rng_um * 1e-6)
        return min(max(math.asin(min(s, 0.05)), math.radians(0.2)), math.radians(3.0))

    def pair(f_ref, a_ref, rng_um, label):
        """Tilt away from the reference frame, take a frame and measure the height error."""
        p = _tilt_to(stage, tilt_for(rng_um))
        f = cam.grab(label)
        ds = math.sin(p.a) - math.sin(a_ref)
        if abs(ds) < 1e-3:
            print("tilt not reached: a=%.4f deg" % math.degrees(p.a))
            return None
        s, psr = _peak(_zmap(cam, f_ref, f))
        h, cos = _signed_height(s, cam.pix, ds)
        rec = {"shift_px": [float(s[0]), float(s[1])], "psr": psr, "cos": cos, "h_um": h * 1e6,
               "tilt_ref_deg": math.degrees(a_ref), "tilt_deg": math.degrees(p.a), "pixel_nm": cam.pix * 1e9}
        out["measurements"].append(rec)
        print("pair %s: shift=(%.2f, %.2f)px psr=%.1f cos=%.4f tilt %.4f->%.4f deg h=%.3f um"
              % (label, s[0], s[1], psr, cos, rec["tilt_ref_deg"], rec["tilt_deg"], h * 1e6))
        return {"h": h, "cos": cos, "psr": psr, "shift": s, "ds": ds, "f": f, "f_ref": f_ref,
                "a_ref": a_ref, "a": p.a, "z": float(p.z)}

    try:
        a_ref = float(start.a)
        if abs(a_ref) > math.radians(0.05):
            a_ref = float(_tilt_to(stage, 0.0).a)

        # 1. Measure the height error; change area only if the view gives no clear correlation.
        good, best = None, None
        spots = [(0.0, 0.0), (1.5e-6, 0.0), (-1.5e-6, 0.0), (0.0, 1.5e-6), (0.0, -1.5e-6)]
        for k, (dx, dy) in enumerate(spots):
            if k:
                relocated = True
                stage.absolute_move(StagePosition(x=x0 + dx, y=y0 + dy, a=0.0))
                a_ref = float(stage.position.a)
                print("weak view: trying area %d" % k)
            f0 = cam.grab("F0")
            if cam.lit < 0.6:
                f0 = _spread_beam(m, cam, f0)
            r = pair(f0, a_ref, range_um, "F1")
            if r is None:
                continue
            if r["psr"] >= psr_good and abs(r["h"]) < 1.5e-6:
                # Small reading: either nearly eucentric or a false lock. A larger tilt tells them apart.
                r2 = pair(f0, a_ref, 8.0, "F1-large")
                if r2 is None or r2["psr"] < psr_good or abs(r2["h"] - r["h"]) > 0.5e-6:
                    print("small reading not confirmed")
                    continue
                r = r2
            if best is None or r["psr"] > best["psr"]:
                best = r
            if r["psr"] >= psr_good:
                good = r
                break
        if good is None and best is not None and best["psr"] >= psr_min and abs(best["cos"]) > 0.95:
            print("using the best weak measurement, psr=%.1f" % best["psr"])
            good = best
        if good is None:
            out["status"] = "no_reliable_measurement"
            print("no reliable measurement: Z left unchanged")
            return out

        # 2. Correct Z.
        h = good["h"]
        z_ref = good["z"]
        z_target = z_ref - h
        if good is best and abs(float(stage.position.a) - good["a"]) > math.radians(0.02):
            _tilt_to(stage, good["a"])
        p = _z_to(stage, z_target)
        out["z_moves_um"].append((p.z - z_ref) * 1e6)
        z_final = z_target
        print("Z move %.3f um (target %.3f, read %.3f)"
              % ((p.z - z_ref) * 1e6, z_target * 1e6, p.z * 1e6))

        # 3. Test the sign: still tilted, the shift against the tilt-0 frame is ~0 if right, ~2x if wrong.
        mag = float(np.linalg.norm(good["shift"]))
        verdict = "not_tested"
        if mag >= 6.0 and not (relocated and good is not best):
            rad = min(6.0, mag / 2.0)
            f2 = cam.grab("F2-check")

            def judge(zm, name):
                q0 = _near(zm, (0.0, 0.0), rad)
                q2 = _near(zm, 2.0 * good["shift"], rad)
                s, psr = _peak(zm)
                out["check_" + name] = {"z_right": q0, "z_wrong": q2, "psr": psr,
                                        "peak_px": [float(s[0]), float(s[1])]}
                print("sign check %s: right=%.1f wrong=%.1f peak=(%.2f, %.2f) psr=%.1f"
                      % (name, q0, q2, s[0], s[1], psr))
                if q2 > 12.0 and q2 > 1.5 * q0:
                    return "flip", s, psr
                if q0 > 8.0 and q0 > 1.5 * q2:
                    return "ok", s, psr
                return "unclear", s, psr

            verdict, _s, _p = judge(_zmap(cam, good["f_ref"], f2), "F2_vs_F0")
            if verdict == "unclear":
                # The Z move may have changed the focus: compare two frames taken at the same Z.
                a2 = float(stage.position.a)
                a3 = float(_tilt_to(stage, 0.0).a)
                f3 = cam.grab("F3-check")
                verdict, s, psr = judge(_zmap(cam, f3, f2), "F2_vs_F3")
                ds = math.sin(a2) - math.sin(a3)
                if verdict == "unclear" and psr >= 25.0 and abs(ds) > 1e-3:
                    hr, cr = _signed_height(s, cam.pix, ds)
                    if abs(hr) > 0.3e-6 and abs(cr) > 0.95:
                        z_final = z_target - hr
                        verdict = "residual_corrected"
                        print("clear residual %.3f um: corrected" % (hr * 1e6))
            if verdict == "flip":
                z_final = z_ref + h
                print("sign was wrong: new Z target %.3f um" % (z_final * 1e6))
        out["sign_check"] = verdict
        out["height_error_um"] = (z_ref - z_final) * 1e6
        out["status"] = "ok" if verdict in ("ok", "flip", "residual_corrected") else "ok_sign_unconfirmed"
        return out

    finally:
        # 4. Tilt back to 0, restore what is not the result, and make sure Z is where it should be.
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
        out["z_start_um"] = z0 * 1e6
        out["z_final_um"] = float(p.z) * 1e6
        out["tilt_final_deg"] = math.degrees(float(p.a))
        out["relocated"] = relocated
        out["frames"] = cam.n
        out["elapsed_s"] = time.time() - cam.t0
        print("final: z=%.3f um (start %.3f), tilt=%.4f deg, frames=%d, %.1fs, status=%s"
              % (out["z_final_um"], out["z_start_um"], out["tilt_final_deg"], cam.n,
                 out["elapsed_s"], out["status"]))
```