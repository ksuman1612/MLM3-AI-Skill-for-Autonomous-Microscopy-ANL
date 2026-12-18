## Diagnosis and plan (first version, no run evidence yet)

- **Where to measure.** At ~100 kx the field is about 0.5 µm. A 5-15 µm height error at a 1° tilt shifts the image by up to ~0.26 µm, which is close to wrapping round. So I measure at a mid magnification near 5 kx (non-LM if possible), where the field is about 10 µm.
- **Choosing the tilt.** The tilt is picked at run time from the measured pixel size. I want 20 µm × sin(a) ≤ 0.3 × field, with a capped at 10°. That keeps the worst-case shift (error plus trial step) well inside the frame.
- **Illumination.** If the beam does not fill the field (dark fraction of a smoothed frame > 5 %), I spread it. I probe `intensity` ±0.15, pick the better direction, and step until the field is lit.
- **Shift measurement.** I flat-field the frames (divide by a heavy blur) and use Hann-windowed, low-pass-weighted phase correlation with parabolic subpixel refinement. Each reading is gated on peak-to-sidelobe ratio (PSR). If the view is weak (a hole), I move the stage 4 µm in x and restart, at most twice.
- **Calibration (3 frames).** Take F_ref at tilt 0, z0. Tilt to +a and read back the real angle; take F_a0, giving shift s0. Make a trial Z step of +5 µm, read back z1; take F_a1, giving s1.
  - k = (s1 - s0)/(z1 - z0) is a signed 2-D vector in px/m, so no sign assumption is needed.
  - Eucentric z is where s = k·z + c crosses zero, from a least-squares fit over all points.
  - The ratio |k|·pix/sin(a) is logged as a sanity check (expected ≈ 1).
- **Correction loop.** Move to the estimate (with a backlash retry from below and readback), take one verify frame at tilt a, and refit. Stop when |residual| < 0.15 µm; at most 4 rounds.
- **Final check.** Return the tilt to 0 and take one frame at the same z. Comparing it with the last tilted frame gives the pure tilt shift at the final z, free of the defocus-shift and reference-z biases. If it shows more than 0.2 µm, I apply one blind Z correction with the calibrated k.
- **Restore.** Magnification and intensity are restored, and the tilt forced to 0, in `finally`. Every measurement is printed.

```python
"""Eucentric height for the TEM twin: tilt-induced image shift measured by phase correlation at mid magnification,
signed response calibrated at run time with a trial Z step, corrected with verification frames."""
import math
import time
import numpy as np
from scipy.ndimage import gaussian_filter
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point, StagePosition

SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Find the eucentric stage height from the image shift between stage tilts, calibrated with a "
                        "trial Z step, and set stage Z there.",
         "parameters": {"target_mag": 5000, "dz_max_um": 20.0, "max_tilt_deg": 10.0, "min_tilt_deg": 2.0,
                        "trial_step_um": 5.0, "stop_um": 0.15, "final_fix_um": 0.2, "psr_min": 7.0,
                        "max_iter": 4, "exposure": 0.1}}

_N = 512


class _Ctx:
    def __init__(self, m, exposure):
        self.m = m
        self.exposure = exposure
        self.frames = 0
        self.pix = None

    def frame(self):
        img = self.m.acquisition.acquire_camera_image(CameraType.BM_CETA, _N, self.exposure)
        self.frames += 1
        try:
            self.pix = float(img.metadata.binary_result.pixel_size.x)
        except Exception:
            pass
        return np.asarray(img.data, dtype=float)


def _dark_frac(raw):
    sm = gaussian_filter(raw, 8)
    p = np.percentile(sm, 99.5)
    if p <= 0:
        return 1.0
    return float(np.mean(sm < 0.15 * p))


_HANN = None
_W = None


def _prep(raw):
    global _HANN
    im = gaussian_filter(raw.astype(float), 1.0)
    bl = gaussian_filter(im, 24)
    im = im / (bl + 0.05 * max(float(np.median(bl)), 1e-9)) - 1.0
    im -= im.mean()
    if _HANN is None or _HANN.shape != im.shape:
        _HANN = np.outer(np.hanning(im.shape[0]), np.hanning(im.shape[1]))
    return im * _HANN


def _shift(a_raw, b_raw):
    """Shift (dy, dx) in px such that b ~ a moved by (dy, dx); plus PSR quality."""
    global _W
    a, b = _prep(a_raw), _prep(b_raw)
    ny, nx = a.shape
    if _W is None or _W.shape != a.shape:
        fy = np.fft.fftfreq(ny)[:, None]
        fx = np.fft.fftfreq(nx)[None, :]
        _W = np.exp(-(fy ** 2 + fx ** 2) / (2 * 0.12 ** 2))
    Fa, Fb = np.fft.fft2(a), np.fft.fft2(b)
    R = Fb * np.conj(Fa)
    R = R / (np.abs(R) + 1e-12) * _W
    r = np.fft.ifft2(R).real
    i, j = np.unravel_index(int(np.argmax(r)), r.shape)

    def sub(vm, v0, vp):
        den = vm - 2 * v0 + vp
        return 0.5 * (vm - vp) / den if den < 0 else 0.0
    di = sub(r[(i - 1) % ny, j], r[i, j], r[(i + 1) % ny, j])
    dj = sub(r[i, (j - 1) % nx], r[i, j], r[i, (j + 1) % nx])
    dy = i + di
    dx = j + dj
    if dy > ny / 2:
        dy -= ny
    if dx > nx / 2:
        dx -= nx
    rr = np.roll(r, (ny // 2 - i, nx // 2 - j), axis=(0, 1))
    mask = np.ones_like(rr, bool)
    mask[ny // 2 - 6:ny // 2 + 7, nx // 2 - 6:nx // 2 + 7] = False
    side = rr[mask]
    psr = float((r[i, j] - side.mean()) / (side.std() + 1e-12))
    return np.array([dy, dx]), psr


def _move_z(st, target, tol=30e-9):
    st.absolute_move(StagePosition(z=float(target)))
    z = float(st.position.z)
    if abs(z - target) > tol:
        st.absolute_move(StagePosition(z=float(target - 0.5e-6)))
        st.absolute_move(StagePosition(z=float(target)))
        z = float(st.position.z)
    if abs(z - target) > tol:
        st.absolute_move(StagePosition(z=float(target)))
        z = float(st.position.z)
    return z


def _move_a(st, a):
    st.absolute_move(StagePosition(a=float(a)))
    return float(st.position.a)


def _fit(points):
    """Fit s = k*z + c (2-D vectors). Return k, c, z_euc."""
    zs = np.array([p[0] for p in points])
    S = np.array([p[1] for p in points])
    A = np.vstack([zs, np.ones_like(zs)]).T
    coef, *_ = np.linalg.lstsq(A, S, rcond=None)
    k, c = coef[0], coef[1]
    kk = float(k @ k)
    ze = -float(c @ k) / kk if kk > 0 else float("nan")
    return k, c, ze


def _ensure_lit(ctx, m, raw, log):
    d0 = _dark_frac(raw)
    print(f"illum: dark_frac={d0:.3f} intensity={m.optics.intensity:.4f}")
    if d0 < 0.05:
        return raw
    i0 = float(m.optics.intensity)
    best = (d0, i0, raw)
    trials = []
    for s in (+0.15, -0.15):
        iv = min(max(i0 + s, 0.0), 1.0)
        m.optics.intensity = iv
        r = ctx.frame()
        d = _dark_frac(r)
        trials.append((d, iv, r, s))
        print(f"illum probe: intensity={iv:.4f} dark_frac={d:.3f}")
    trials.sort(key=lambda t: t[0])
    d, iv, r, s = trials[0]
    if d < best[0]:
        best = (d, iv, r)
        for _ in range(4):
            if best[0] < 0.05:
                break
            nv = min(max(best[1] + s, 0.0), 1.0)
            if nv == best[1]:
                break
            m.optics.intensity = nv
            r = ctx.frame()
            d = _dark_frac(r)
            print(f"illum step: intensity={nv:.4f} dark_frac={d:.3f}")
            if d < best[0]:
                best = (d, nv, r)
            else:
                break
    m.optics.intensity = best[1]
    log["intensity_used"] = best[1]
    log["dark_frac"] = best[0]
    if best[1] != iv or best[2] is not r:
        # the frame in hand was taken at a different intensity; take a fresh reference at the chosen one
        if not (best[1] == float(m.optics.intensity) and best[2] is r):
            pass
    print(f"illum chosen: intensity={best[1]:.4f} dark_frac={best[0]:.3f}")
    # Re-acquire reference at the chosen intensity only if the best frame is not the last one taken
    return best[2] if best[2] is r else ctx.frame()


def run(microscope, target_mag=5000, dz_max_um=20.0, max_tilt_deg=10.0, min_tilt_deg=2.0, trial_step_um=5.0,
        stop_um=0.15, final_fix_um=0.2, psr_min=7.0, max_iter=4, exposure=0.1):
    t0 = time.time()
    m = microscope
    st = m.specimen.stage
    ctx = _Ctx(m, exposure)
    log = {}
    mag_obj = m.optics.magnification
    mag0 = mag_obj.value
    int0 = float(m.optics.intensity)
    p0 = st.position
    z_start = float(p0.z)
    a_start = float(p0.a)
    print(f"start: z={z_start*1e6:.3f}um a={math.degrees(a_start):.3f}deg mag={mag0.nominal} int={int0:.4f}")
    log["z_start_um"] = z_start * 1e6
    try:
        # --- magnification ---
        mags = list(mag_obj.available_values)
        cand = [v for v in mags if str(v.objective_lens_mode) != "LM" and 2000 <= v.nominal <= 20000]
        if not cand:
            cand = mags
        mag = min(cand, key=lambda v: abs(math.log(v.nominal / float(target_mag))))
        mag_obj.value = mag
        print(f"mag set {mag.nominal} ({mag.objective_lens_mode})")
        log["mag_used"] = mag.nominal

        if abs(a_start) > 1e-4:
            _move_a(st, 0.0)

        x_base = float(p0.x)
        result = None
        for attempt in range(3):
            if attempt > 0:
                _move_a(st, 0.0)
                st.absolute_move(StagePosition(x=float(x_base + 4e-6 * attempt)))
                print(f"relocate: x={st.position.x*1e6:.3f}um")
            # --- reference at tilt 0 ---
            ref = ctx.frame()
            if attempt == 0:
                ref = _ensure_lit(ctx, m, ref, log)
            pix = ctx.pix
            field = pix * _N
            sin_a = min(math.sin(math.radians(max_tilt_deg)), 0.3 * field / (dz_max_um * 1e-6))
            sin_a = max(sin_a, math.sin(math.radians(min_tilt_deg)))
            a_cmd = math.asin(sin_a)
            print(f"pix={pix*1e9:.2f}nm field={field*1e6:.2f}um tilt_cmd={math.degrees(a_cmd):.2f}deg")
            log["pixel_nm"] = pix * 1e9
            a1 = _move_a(st, a_cmd)
            print(f"tilt reached {math.degrees(a1):.3f}deg")
            z0 = float(st.position.z)
            fa0 = ctx.frame()
            s0, q0 = _shift(ref, fa0)
            print(f"F_a0: z={z0*1e6:.3f}um shift=({s0[0]:.2f},{s0[1]:.2f})px psr={q0:.1f} "
                  f"|dz|~{np.hypot(*s0)*pix/math.sin(a1)*1e6:.2f}um")
            if q0 < psr_min:
                print("weak correlation -> relocate")
                continue
            # --- trial Z step ---
            z1 = _move_z(st, z0 + trial_step_um * 1e-6)
            fa1 = ctx.frame()
            s1, q1 = _shift(ref, fa1)
            sd, qd = _shift(fa0, fa1)
            print(f"F_a1: z={z1*1e6:.3f}um shift=({s1[0]:.2f},{s1[1]:.2f})px psr={q1:.1f}; "
                  f"direct d=({sd[0]:.2f},{sd[1]:.2f}) psr={qd:.1f}")
            if q1 < psr_min:
                print("weak correlation after trial step -> relocate")
                _move_z(st, z0)
                continue
            result = (ref, a1, pix, [(z0, s0), (z1, s1)], fa1)
            break
        if result is None:
            raise RuntimeError("no usable correlation after relocations")

        ref, a1, pix, points, last_frame = result
        k, c, ze = _fit(points)
        kn = float(np.linalg.norm(k))
        ratio = kn * pix / math.sin(a1)
        print(f"k=({k[0]*1e-6:.3f},{k[1]*1e-6:.3f})px/um |k|*pix/sin(a)={ratio:.3f} z_euc_est={ze*1e6:.3f}um")
        log["k_ratio"] = ratio
        log["tilt_deg"] = math.degrees(a1)
        log["dz0_est_um"] = (points[0][0] - ze) * 1e6
        if not (0.4 < ratio < 2.5):
            print("WARNING: calibration ratio implausible")

        history = []
        z_cur = points[-1][0]
        for it in range(int(max_iter)):
            k, c, ze = _fit(points) if len(points) >= 2 else (k, c, ze)
            ze = min(max(ze, z_start - 30e-6), z_start + 30e-6)
            z_cur = _move_z(st, ze)
            f = ctx.frame()
            s, q = _shift(ref, f)
            dz = float(s @ k) / float(k @ k)
            print(f"iter{it}: target={ze*1e6:.3f}um z={z_cur*1e6:.3f}um shift=({s[0]:.2f},{s[1]:.2f}) "
                  f"psr={q:.1f} resid={dz*1e6:+.3f}um")
            history.append({"z_um": z_cur * 1e6, "resid_um": dz * 1e6, "psr": q})
            if q < psr_min:
                print("weak verify frame; keeping position")
                last_frame = f
                break
            points.append((z_cur, s))
            last_frame = f
            if abs(dz) < stop_um * 1e-6:
                break
        log["iterations"] = history

        # --- return tilt, final check at the same z ---
        a_end = _move_a(st, 0.0)
        z_fin = float(st.position.z)
        ff = ctx.frame()
        sf, qf = _shift(ff, last_frame)
        dzf = float(sf @ k) / float(k @ k)
        print(f"final check: a={math.degrees(a_end):.3f}deg z={z_fin*1e6:.3f}um shift=({sf[0]:.2f},{sf[1]:.2f}) "
              f"psr={qf:.1f} resid={dzf*1e6:+.3f}um")
        log["final_check_resid_um"] = dzf * 1e6
        log["final_check_psr"] = qf
        if qf >= psr_min and final_fix_um * 1e-6 < abs(dzf) < 3e-6:
            z_fin = _move_z(st, z_fin - dzf)
            print(f"blind final fix -> z={z_fin*1e6:.3f}um")
            log["final_fix_applied_um"] = -dzf * 1e6
        log["z_final_um"] = z_fin * 1e6
        log["z_move_total_um"] = (z_fin - z_start) * 1e6
        log["tilt_final_deg"] = math.degrees(a_end)
    finally:
        try:
            if abs(float(st.position.a)) > 1e-4:
                _move_a(st, 0.0)
        except Exception:
            pass
        try:
            mag_obj.value = mag0
        except Exception:
            pass
        try:
            m.optics.intensity = int0
        except Exception:
            pass
    log["frames"] = ctx.frames
    log["seconds"] = time.time() - t0
    print(f"done: frames={ctx.frames} time={log['seconds']:.1f}s")
    return log
```