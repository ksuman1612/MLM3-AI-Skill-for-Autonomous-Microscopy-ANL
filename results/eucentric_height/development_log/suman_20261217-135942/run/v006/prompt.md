Repair the skill for the task `eucentric_height`. This is iteration 6.

## Attempts so far

- v001: train 0/3 (stopped after seed 1), mean final error 14.8, mean 50.9 s - seed 1: RuntimeError: no usable correlation after relocations
    change made: ## Diagnosis and plan (first version, no run evidence yet)
- v002: train 0/3 (stopped after seed 1), mean final error 21.63, mean 34.5 s - seed 1: {"start_um": 14.798747162218206, "end_um": 21.626793302641396}
    change made: ## Diagnosis
- v003: train 3/3, holdout 3/3, mean final error 0.1439, mean 8.1 s
    change made: ## Diagnosis
- v004: train 3/3, holdout 3/3, mean final error 0.02996, mean 5.9 s
    change made: **Diagnosis.** v003 passed all 6 seeds with 4 frames: pair 1 plus a verification pair. The ground truth shows the verification pair makes the result worse. The metric equals start_um + z_final; for ex
- v005: train 3/3, holdout 3/3, mean final error 0.03038, mean 3.9 s
    change made: **Diagnosis.** v004 passed all 6 seeds with 2 frames, which is the minimum: one stage-tilt pair is the only way to see the height error. Its residuals were 0.012–0.048 µm against a 0.5 µm tolerance, s



## The version just tested (v005)

```python
"""Eucentric height for the TEM twin: one small-tilt pair at the start Z gives |dz| and direction, the sign comes from
the instrument's tilt-shift direction (verified at run time); Z is corrected in one shot (combined with tilt return).
A verification pair (with sign-flip refit) is only run when the first measurement looks suspicious."""
import math
import time
import numpy as np
from scipy.ndimage import gaussian_filter
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point, StagePosition

SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Measure the tilt-induced image shift at a small stage tilt, sign it with the instrument's "
                        "tilt-shift direction and move Z to eucentric in one shot (verification only if suspicious).",
         "parameters": {"dz_design_um": 30.0, "wrap_frac": 0.4, "psr_min": 8.0, "relocate_um": 1.5,
                        "accept_abs_um": 1.5, "accept_rel": 0.3, "fix_min_um": 0.05, "exposure": 0.1,
                        "trust_psr": 40.0, "trust_cos": 0.95, "trust_max_um": 22.0}}

_N = 512
# Image direction (row, col) of the shift of the +tilt frame relative to the 0-tilt frame when the specimen is
# ABOVE eucentric (positive height error). Instrument constant (measured cos > 0.9999 on all seeds).
_U_POS = np.array([0.1034, -0.9946])


class _Ctx:
    def __init__(self, m, exposure):
        self.m = m
        self.exposure = exposure
        self.frames = 0
        self.pix = None
        self.int_changed = False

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
    """Shift (dy, dx) in px of b relative to a; plus peak-to-sidelobe ratio."""
    global _W
    a, b = _prep(a_raw), _prep(b_raw)
    ny, nx = a.shape
    if _W is None or _W.shape != a.shape:
        fy = np.fft.fftfreq(ny)[:, None]
        fx = np.fft.fftfreq(nx)[None, :]
        _W = np.exp(-(fy ** 2 + fx ** 2) / (2 * 0.15 ** 2))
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


def _move_z(st, target, tol=30e-9, with_a0=False):
    """Move Z (optionally also tilt to 0 in the same call). Returns (z, a) read back."""
    if with_a0:
        st.absolute_move(StagePosition(z=float(target), a=0.0))
    else:
        st.absolute_move(StagePosition(z=float(target)))
    p = st.position
    z, a = float(p.z), float(p.a)
    for _ in range(2):
        if abs(z - target) <= tol:
            break
        st.absolute_move(StagePosition(z=float(target - 0.5e-6)))
        st.absolute_move(StagePosition(z=float(target)))
        p = st.position
        z, a = float(p.z), float(p.a)
    return z, a


def _move_a(st, a):
    st.absolute_move(StagePosition(a=float(a)))
    return float(st.position.a)


def _ensure_lit(ctx, m, raw, log, i0):
    d0 = _dark_frac(raw)
    print(f"illum: dark_frac={d0:.3f} intensity={i0:.4f}")
    log["dark_frac_start"] = d0
    if d0 < 0.08:
        return raw
    best = (d0, i0, raw)
    last = None
    ctx.int_changed = True
    for step in (0.03, 0.06, 0.1, 0.15):
        for s in (+step, -step):
            iv = min(max(i0 + s, 0.0), 1.0)
            m.optics.intensity = iv
            r = ctx.frame()
            last = (iv, r)
            d = _dark_frac(r)
            print(f"illum probe: intensity={iv:.4f} dark_frac={d:.3f}")
            if d < best[0]:
                best = (d, iv, r)
            if best[0] < 0.05:
                break
        if best[0] < 0.05:
            break
    m.optics.intensity = best[1]
    log["intensity_used"] = best[1]
    print(f"illum chosen: intensity={best[1]:.4f} dark_frac={best[0]:.3f}")
    if last is not None and last[0] == best[1] and last[1] is best[2]:
        return best[2]
    return ctx.frame()


def run(microscope, dz_design_um=30.0, wrap_frac=0.4, psr_min=8.0, relocate_um=1.5, accept_abs_um=1.5,
        accept_rel=0.3, fix_min_um=0.05, exposure=0.1, trust_psr=40.0, trust_cos=0.95, trust_max_um=22.0):
    t0 = time.time()
    m = microscope
    st = m.specimen.stage
    ctx = _Ctx(m, exposure)
    log = {}
    int0 = float(m.optics.intensity)
    p0 = st.position
    z_start = float(p0.z)
    x_base = float(p0.x)
    print(f"start: z={z_start*1e6:.3f}um a={math.degrees(float(p0.a)):.3f}deg int={int0:.4f}")
    log["z_start_um"] = z_start * 1e6
    state = {"a": float(p0.a), "reloc": 0, "clean": False}
    try:
        if abs(state["a"]) > 1e-4:
            state["a"] = _move_a(st, 0.0)
        first = _ensure_lit(ctx, m, ctx.frame(), log, int0)
        pix = ctx.pix
        field = pix * _N
        log["pixel_nm"] = pix * 1e9
        sin_small = wrap_frac * field / (dz_design_um * 1e-6)
        sin_small = min(max(sin_small, math.sin(math.radians(0.2))), math.sin(math.radians(3.0)))
        a_small = math.asin(sin_small)
        print(f"pix={pix*1e9:.3f}nm field={field*1e6:.3f}um tilt={math.degrees(a_small):.3f}deg")
        log["tilt_deg"] = math.degrees(a_small)
        cache = {"f0": first}

        def pair():
            if abs(state["a"]) < 0.5 * a_small:
                f_lo = cache.pop("f0", None)
                if f_lo is None:
                    f_lo = ctx.frame()
                s_lo = math.sin(state["a"])
                state["a"] = _move_a(st, a_small)
                f_hi = ctx.frame()
                s_hi = math.sin(state["a"])
            else:
                cache.pop("f0", None)
                f_hi = ctx.frame()
                s_hi = math.sin(state["a"])
                state["a"] = _move_a(st, 0.0)
                f_lo = ctx.frame()
                s_lo = math.sin(state["a"])
            sh, q = _shift(f_lo, f_hi)
            ds = s_hi - s_lo
            print(f"pair: a_lo={math.degrees(math.asin(s_lo)):.4f} a_hi={math.degrees(math.asin(s_hi)):.4f}deg "
                  f"shift=({sh[0]:.2f},{sh[1]:.2f})px psr={q:.1f}")
            return sh, q, ds

        def relocate():
            state["reloc"] += 1
            if abs(state["a"]) > 1e-4:
                state["a"] = _move_a(st, 0.0)
            k = state["reloc"]
            dx = relocate_um * 1e-6 * ((k + 1) // 2) * (1 if k % 2 else -1)
            st.absolute_move(StagePosition(x=float(x_base + dx)))
            cache.pop("f0", None)
            print(f"relocate: x={float(st.position.x)*1e6:.3f}um")

        def good_pair(tries=4):
            for _ in range(tries):
                sh, q, ds = pair()
                if q >= psr_min and abs(ds) > 1e-5:
                    return sh, q, ds
                print("weak correlation -> relocate")
                relocate()
            raise RuntimeError("no usable correlation after relocations")

        def zmove(target):
            """Move Z with tilt returned to 0 in the same call; re-zero tilt only if needed."""
            z, a = _move_z(st, target, with_a0=True)
            state["a"] = a
            if abs(a) > 1e-4:
                state["a"] = _move_a(st, 0.0)
            return z

        # --- pair 1 at start Z ---
        z0 = z_start
        s1, q1, ds1 = good_pair()
        n1 = float(np.hypot(*s1))
        proj = float(s1 @ _U_POS)
        cosang = abs(proj) / max(n1, 1e-9)
        sign = 1.0 if proj >= 0 else -1.0
        if n1 > 8.0 and cosang > 0.7:
            u = sign * s1 / n1
        else:
            u = _U_POS.copy()
        m0 = float(s1 @ u) * pix / ds1
        print(f"pair1: z={z0*1e6:.3f}um |dz|={n1*pix/abs(ds1)*1e6:.3f}um cos(dir,ref)={cosang:.3f} "
              f"signed h0={m0*1e6:+.3f}um psr={q1:.1f}")
        log.update({"h0_um": m0 * 1e6, "dir_cos": cosang, "psr1": q1, "ds1": ds1})

        small_ok = abs(m0) < 2e-6
        trusted = (q1 >= trust_psr and abs(m0) <= trust_max_um * 1e-6 and
                   (small_ok or (n1 > 8.0 and cosang >= trust_cos)))
        log["one_shot"] = bool(trusted)

        z_t = zmove(z0 - m0)
        z_fin = z_t
        print(f"moved z -> {z_t*1e6:.3f}um a={math.degrees(state['a']):.4f}deg (one_shot={trusted})")

        if not trusted:
            print("pair1 suspicious -> verification pair")
            s2, q2, ds2 = good_pair()
            r = float(s2 @ u) * pix / ds2
            print(f"verify: z={z_t*1e6:.3f}um resid={r*1e6:+.3f}um psr={q2:.1f}")
            log.update({"verify_resid_um": r * 1e6, "verify_psr": q2})
            if abs(r) <= max(accept_abs_um * 1e-6, accept_rel * abs(m0)):
                if abs(r) > max(fix_min_um * 1e-6, 0.3e-6):
                    z_fin = zmove(z_t - r)
                    print(f"fix -> z={z_fin*1e6:.3f}um")
                log["sign_flip"] = False
            else:
                dzm = z_t - z0
                k = (r - m0) / dzm if abs(dzm) > 0.5e-6 else 0.0
                if 0.3 < abs(k) < 3.0:
                    z_e = z0 - m0 / k
                else:
                    z_e = z0 + m0
                print(f"large residual: slope={k:.3f} -> z_euc_est={z_e*1e6:.3f}um")
                log["sign_flip"] = True
                log["slope"] = k
                z_e = min(max(z_e, z_start - 40e-6), z_start + 40e-6)
                z_t2 = zmove(z_e)
                z_fin = z_t2
                s3, q3, ds3 = good_pair()
                if k < 0:
                    u = -u
                r3 = float(s3 @ u) * pix / ds3
                print(f"verify2: z={z_t2*1e6:.3f}um resid={r3*1e6:+.3f}um psr={q3:.1f}")
                log["verify2_resid_um"] = r3 * 1e6
                if max(fix_min_um * 1e-6, 0.3e-6) < abs(r3) <= max(accept_abs_um * 1e-6, 0.5 * abs(z_e - z_t)):
                    z_fin = zmove(z_t2 - r3)
                    print(f"fix -> z={z_fin*1e6:.3f}um")
                elif abs(state["a"]) > 1e-4:
                    state["a"] = _move_a(st, 0.0)
        if abs(state["a"]) > 1e-4:
            state["a"] = _move_a(st, 0.0)
        log["z_final_um"] = z_fin * 1e6
        log["z_move_total_um"] = (z_fin - z_start) * 1e6
        log["tilt_final_deg"] = math.degrees(state["a"])
        log["relocations"] = state["reloc"]
        state["clean"] = abs(state["a"]) <= 1e-4
    finally:
        if not state["clean"]:
            try:
                if abs(float(st.position.a)) > 1e-4:
                    _move_a(st, 0.0)
            except Exception:
                pass
        if ctx.int_changed:
            try:
                m.optics.intensity = int0
            except Exception:
                pass
    log["frames"] = ctx.frames
    log["seconds"] = time.time() - t0
    print(f"done: z={log.get('z_final_um', float('nan')):.3f}um frames={ctx.frames} time={log['seconds']:.1f}s")
    return log

```

## What happened

### seed 1: PASS in 3.7 s
check (ground truth): {"start_um": 14.798747162218206, "end_um": 0.03223163926106132}
returned: {"z_start_um": 0.0, "dark_frac_start": 0.045223236083984375, "pixel_nm": 1.19509298, "tilt_deg": 0.467452883749854, "h0_um": 14.766515522957144, "dir_cos": 0.9999597373704642, "psr1": 159.0713395355598, "ds1": 0.008158501410133334, "one_shot": true, "z_final_um": -14.766515522957143, "z_move_total_um": -14.766515522957143, "tilt_final_deg": 0.0, "relocations": 0, "frames": 2, "seconds": 3.8454272747039795}

### seed 2: PASS in 4.1 s
check (ground truth): {"start_um": -6.078914064634592, "end_um": 0.04656903857790606}
returned: {"z_start_um": 0.0, "dark_frac_start": 0.0, "pixel_nm": 1.19509298, "tilt_deg": 0.467452883749854, "h0_um": -6.125483103212498, "dir_cos": 0.9999559521765139, "psr1": 299.45875866456754, "ds1": 0.008158501410133334, "one_shot": true, "z_final_um": 6.125483103212498, "z_move_total_um": 6.125483103212498, "tilt_final_deg": 0.0, "relocations": 0, "frames": 2, "seconds": 4.261518955230713}

### seed 3: PASS in 3.9 s
check (ground truth): {"start_um": 10.420811523101293, "end_um": 0.012354263833762147}
returned: {"z_start_um": 0.0, "dark_frac_start": 0.00507354736328125, "pixel_nm": 1.19509298, "tilt_deg": 0.467452883749854, "h0_um": 10.40845725926753, "dir_cos": 0.9999591216559381, "psr1": 176.13854934190408, "ds1": 0.008158501410133334, "one_shot": true, "z_final_um": -10.40845725926753, "z_move_total_um": -10.40845725926753, "tilt_final_deg": 0.0, "relocations": 0, "frames": 2, "seconds": 3.865919828414917}

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 4.3 s

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


## Optimise the score

v005 passed every seed with score 0.9865. The best version that passes every seed is v005: score 0.9865 (mean 4.1 s over train
and holdout seeds). Score = success rate / (1 + mean run seconds / 300); run time is almost exactly camera frames x
~1-2.5 s. Write a version with a higher score: the same reliability with less run time (fewer frames, fewer
iterations). Do not trade reliability for speed: one failed seed in three costs about 0.3, a saved frame about 0.005.
The factory stops when a version no longer raises the best score by at least 0.005.

Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]