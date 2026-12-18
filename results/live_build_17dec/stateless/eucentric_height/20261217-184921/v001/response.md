**Plan (first version, no run evidence yet)**

- **Measure:** one frame at tilt 0 and one at about +0.47°, both at the start magnification. The tilt is chosen so that even a 30 µm error shifts the image by only 0.4 of the field, so nothing wraps. The shift comes from whitened phase correlation.
- **Convert:** |dz| = shift × pixel size / (sin a1 − sin a0), using the tilts read back from the stage.
- **Sign:** the first guess uses the known image direction of the tilt shift, (row, col) = (0.103, −0.995). My correlation convention has not been tested against that vector, so I don't rely on it alone.
- **Sign check:** I apply the Z move while still tilted and take one more frame. The image should return to its tilt-0 position. If the sign is wrong, the shift doubles and the skill tries the other sign. If neither sign gives a clear result, a fresh tilt pair at each candidate Z decides.
- **Avoid making it worse:** the third frame only decides the sign and never fine-tunes Z, because earlier "refinements" from tiny shifts doubled the error. If no reading can be trusted, Z stays at its start value.
- **Fallbacks:** spread the beam if the field is dark, move in x on a weak view, use a smaller tilt for an implausible reading, and a larger tilt for a very small shift.
- **Stop:** after the sign is confirmed, return the tilt to 0 and check the Z readback. A normal run takes 3 frames. If the logs show the sign is always right, the third frame can be dropped.

```python
"""Eucentric height by a tilt pair: image shift between two tilts -> height error -> one Z move, sign-checked."""
import math
import time

import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Bring the specimen to eucentric height from the image shift between two stage tilts, "
                        "with a check of the sign after the Z move.",
         "parameters": {"design_um": 30.0, "max_h_um": 22.0, "exposure_s": 0.1, "verify": True}}

# (row, col) direction of the image shift of a +tilt frame relative to the tilt-0 frame,
# for a specimen above eucentric height. Used as first guess of the sign and as an axis check.
TILT_DIR = np.array([0.103, -0.995])
TILT_DIR = TILT_DIR / np.linalg.norm(TILT_DIR)


# ---------------------------------------------------------------- image analysis
def _lit_fraction(im):
    small = ndi.gaussian_filter(im, 4)[::4, ::4]
    ref = np.percentile(small, 95)
    return float((small > 0.2 * ref).mean()) if ref > 0 else 0.0


def _prep(im):
    s = ndi.gaussian_filter(im, 1.0)
    bg = ndi.gaussian_filter(im, 24.0)
    floor = max(0.05 * float(np.percentile(bg, 95)), 1e-6)
    f = s / np.maximum(bg, floor) - 1.0
    f[bg < floor] = 0.0
    f -= f.mean()
    win = np.hanning(f.shape[0])[:, None] * np.hanning(f.shape[1])[None, :]
    return np.fft.fft2(f * win)


def _parabola(ym, y0, yp):
    den = ym - 2 * y0 + yp
    return float(np.clip(0.5 * (ym - yp) / den, -0.5, 0.5)) if den < 0 else 0.0


def _shift(FA, FB):
    """Displacement (row, col) of the content of B relative to A, and the peak-to-sidelobe ratio."""
    n0, n1 = FA.shape
    x = FB * np.conj(FA)
    x = x / (np.abs(x) + 1e-12)
    fr = np.fft.fftfreq(n0)[:, None]
    fc = np.fft.fftfreq(n1)[None, :]
    x = x * np.exp(-(fr ** 2 + fc ** 2) / (2 * 0.15 ** 2))
    c = np.real(np.fft.ifft2(x))
    r, k = np.unravel_index(int(np.argmax(c)), c.shape)
    peak = c[r, k]
    dr = r + _parabola(c[(r - 1) % n0, k], peak, c[(r + 1) % n0, k])
    dc = k + _parabola(c[r, (k - 1) % n1], peak, c[r, (k + 1) % n1])
    rolled = np.roll(c, (n0 // 2 - r, n1 // 2 - k), axis=(0, 1))
    keep = np.ones(c.shape, bool)
    keep[n0 // 2 - 6:n0 // 2 + 7, n1 // 2 - 6:n1 // 2 + 7] = False
    side = rolled[keep]
    psr = float((peak - side.mean()) / (side.std() + 1e-12))
    if dr > n0 / 2:
        dr -= n0
    if dc > n1 / 2:
        dc -= n1
    return np.array([dr, dc]), psr


def _wrapped_dist(d, e, shape):
    n = np.array(shape, float)
    v = d - e
    v = v - n * np.round(v / n)
    return float(np.linalg.norm(v))


# ---------------------------------------------------------------- the skill
def run(microscope, design_um=30.0, max_h_um=22.0, exposure_s=0.1, verify=True, **_):
    m = microscope
    stage = m.specimen.stage
    t0 = time.time()
    out = {"frames": 0, "readings": [], "checks": [], "ok": False}

    def grab(tag):
        img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, exposure_s)
        im = np.asarray(img.data).astype(float)
        out["frames"] += 1
        print(f"[{time.time() - t0:5.1f}s] frame {out['frames']} {tag}: mean {im.mean():.1f} std {im.std():.1f}")
        return im, float(img.metadata.binary_result.pixel_size.x)

    def set_tilt(a):
        stage.absolute_move(StagePosition(a=float(a)))
        return float(stage.position.a)

    def set_z(z, a=None):
        """Move Z (optionally with the tilt), read back, and correct a miss of more than 30 nm."""
        cmd = z
        for _i in range(3):
            if a is None:
                stage.absolute_move(StagePosition(z=float(cmd)))
            else:
                stage.absolute_move(StagePosition(z=float(cmd), a=float(a)))
            zr = float(stage.position.z)
            if abs(zr - z) <= 30e-9:
                break
            cmd = cmd + (z - zr)
        return zr

    p = stage.position
    x0, z0, a_start = float(p.x), float(p.z), float(p.a)
    i0 = float(m.optics.intensity)
    intensity_changed = False
    z_goal = z0
    print(f"start: z {z0 * 1e6:.3f} um, tilt {math.degrees(a_start):.3f} deg, intensity {i0:.4f}")

    try:
        a0 = a_start
        if abs(a0) > math.radians(0.05):
            a0 = set_tilt(0.0)

        # ---- reference frame, with a check of the illumination
        im, pix = grab("tilt 0")
        lit = _lit_fraction(im)
        print(f"pixel {pix * 1e9:.3f} nm, lit fraction {lit:.2f}")
        if lit < 0.5:
            best = (lit, i0, im)
            for di in (0.03, -0.03, 0.06, -0.06):
                try:
                    m.optics.intensity = i0 + di
                    intensity_changed = True
                    im_t, _px = grab(f"intensity {i0 + di:.3f}")
                except Exception as e:
                    print("intensity step failed:", e)
                    continue
                l_t = _lit_fraction(im_t)
                print(f"  lit fraction {l_t:.2f}")
                if l_t > best[0]:
                    best = (l_t, i0 + di, im_t)
                if l_t > 0.8:
                    break
            lit, i_best, im = best
            m.optics.intensity = i_best
        F0 = _prep(im)
        shape = im.shape
        field = pix * min(shape)
        out.update(pixel_nm=pix * 1e9, lit_fraction=lit)

        sin_a = 0.4 * field / (design_um * 1e-6)
        a_base = float(np.clip(math.asin(min(sin_a, 0.05)), math.radians(0.2), math.radians(3.0)))

        # ---- tilt pair, repeated only if the reading is not trustworthy
        a_cmd = a_base
        accepted = None
        x_steps = [1.5e-6, -1.5e-6, 3.0e-6]
        for attempt in range(6):
            a1 = set_tilt(a_cmd)
            ds = math.sin(a1) - math.sin(a0)
            if abs(ds) < 1e-4:
                print("tilt not reached, repeating")
                continue
            im1, _px = grab(f"tilt {math.degrees(a1):.3f} deg")
            F1 = _prep(im1)
            s, psr = _shift(F0, F1)
            norm = float(np.linalg.norm(s))
            proj = float(s @ TILT_DIR)
            cosv = proj / max(norm, 1e-9)
            h = proj * pix / ds if abs(cosv) >= 0.95 else math.copysign(norm, proj) * pix / ds
            rd = {"tilt_deg": math.degrees(a1), "shift_px": [float(s[0]), float(s[1])], "psr": psr,
                  "cos": cosv, "h_um": h * 1e6}
            print(f"  shift ({s[0]:.2f}, {s[1]:.2f}) px, PSR {psr:.1f}, cos {cosv:.4f}, h {h * 1e6:.3f} um")

            agrees = any(q["psr"] >= 12 and abs(q["tilt_deg"] - rd["tilt_deg"]) > 0.05
                         and abs(q["h_um"] - rd["h_um"]) < max(0.3, 0.1 * abs(rd["h_um"]))
                         for q in out["readings"])
            out["readings"].append(rd)
            cur = {"s": s, "norm": norm, "h": h, "a1": a1, "ds": ds, "psr": psr}

            small = norm < 8.0
            if psr >= 12 and small and a_cmd < 2.0 * a_base:
                # nearly eucentric: a larger tilt gives a more reliable reading, still far from wrapping
                a_cmd = min(4.0 * a_base, math.radians(3.0))
                accepted = cur
                print("  small shift: repeating at a larger tilt")
                continue
            if psr >= 12 and agrees:
                accepted = cur
                break
            if psr >= 40 and (abs(cosv) >= 0.95 or small) and abs(h) <= max_h_um * 1e-6:
                accepted = cur
                break
            if psr >= 12:
                a_cmd = a_cmd * 0.5
                print("  doubtful reading: repeating at half the tilt")
                continue
            if not x_steps:
                break
            # weak view: new area, new reference frame
            xs = x0 + x_steps.pop(0)
            print(f"  weak correlation: moving to x {xs * 1e6:.2f} um")
            stage.absolute_move(StagePosition(x=float(xs)))
            a0 = set_tilt(0.0)
            im, _px = grab("tilt 0, new area")
            F0 = _prep(im)
            a_cmd = a_base

        if accepted is None:
            print("no trustworthy reading: Z left unchanged")
            out["reason"] = "no trustworthy tilt-pair reading"
        else:
            s, norm, h = accepted["s"], accepted["norm"], accepted["h"]
            a1, ds = accepted["a1"], accepted["ds"]
            out["h_um"] = h * 1e6
            z_goal = z0 - h

            if verify and norm >= 5.0:
                # Z move at the same tilt: the image returns to the tilt-0 position when the sign is right,
                # and the shift doubles when it is wrong.
                if abs(float(stage.position.a) - a1) > math.radians(0.02):
                    a1 = set_tilt(a1)
                tol = max(3.0, 0.2 * norm)
                decided = False
                for sign, zt in ((1, z0 - h), (-1, z0 + h)):
                    zr = set_z(zt)
                    im2, _px = grab(f"check at z {zr * 1e6:.3f} um")
                    d, psr = _shift(F0, _prep(im2))
                    dist = [_wrapped_dist(d, k * s, shape) for k in (0, 1, 2)]
                    out["checks"].append({"z_um": zr * 1e6, "sign": sign, "psr": psr,
                                          "shift_px": [float(d[0]), float(d[1])], "dist_0_1_2": dist})
                    print(f"  shift ({d[0]:.2f}, {d[1]:.2f}) px, PSR {psr:.1f}, "
                          f"distance to 0/1/2 x shift: {dist[0]:.1f}/{dist[1]:.1f}/{dist[2]:.1f}")
                    if psr >= 8 and dist[0] <= tol:
                        z_goal, decided = zt, True
                        out["sign_flipped"] = sign < 0
                        out["residual_um"] = float(np.linalg.norm(d)) * pix / abs(ds) * 1e6
                        break

                if not decided:
                    # A fresh tilt pair at each candidate Z; the smaller height error wins.
                    print("sign not settled: fresh tilt pair at each candidate")
                    results = []
                    for sign, zt in ((1, z0 - h), (-1, z0 + h)):
                        set_z(zt)
                        b0 = set_tilt(0.0)
                        A = _prep(grab("pair, tilt 0")[0])
                        b1 = set_tilt(a1)
                        B = _prep(grab("pair, tilted")[0])
                        d, psr = _shift(A, B)
                        dsb = math.sin(b1) - math.sin(b0)
                        hr = float(np.linalg.norm(d)) * pix / max(abs(dsb), 1e-6)
                        print(f"  sign {sign:+d}: |h| {hr * 1e6:.3f} um, PSR {psr:.1f}")
                        out["checks"].append({"pair_sign": sign, "h_um": hr * 1e6, "psr": psr})
                        if psr >= 8:
                            results.append((hr, sign, zt))
                            if hr < 0.3 * abs(h):
                                break
                    if results:
                        hr, sign, zt = min(results)
                        z_goal = zt
                        decided = hr < 0.3 * abs(h)
                        out["sign_flipped"] = sign < 0
                        out["residual_um"] = hr * 1e6
                out["verified"] = decided
                out["ok"] = decided
            else:
                out["verified"] = False
                out["ok"] = True
    finally:
        # always finish at tilt 0, at the chosen Z, with x and the beam as they were
        try:
            if abs(float(stage.position.x) - x0) > 0.5e-6:
                stage.absolute_move(StagePosition(x=x0))
            z_final = set_z(z_goal, a=0.0)
            a_final = float(stage.position.a)
            out.update(z_start_um=z0 * 1e6, z_goal_um=z_goal * 1e6, z_final_um=z_final * 1e6,
                       tilt_final_deg=math.degrees(a_final))
            print(f"final: z {z_final * 1e6:.3f} um (goal {z_goal * 1e6:.3f}), "
                  f"tilt {math.degrees(a_final):.3f} deg")
        finally:
            if intensity_changed:
                m.optics.intensity = i0

    out["elapsed_s"] = time.time() - t0
    print(f"done: ok={out['ok']}, {out['frames']} frames, {out['elapsed_s']:.1f} s")
    return out
```