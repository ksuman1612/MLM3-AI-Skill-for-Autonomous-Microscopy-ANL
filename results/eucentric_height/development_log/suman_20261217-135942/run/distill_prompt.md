The factory run for the task `eucentric_height` has ended with status: success (score stopped improving).

Your job now is not to write a skill but to update the factory's lesson files, so that the next run (of this task,
and of new tasks on the same microscope) reaches a working skill in fewer iterations.

## Attempt history of this run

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
- v006: train 3/3, holdout 3/3, mean final error 0.03441, mean 4.5 s
    change made: **Diagnosis.** v005 passed all 6 seeds using 2 frames, and its residuals (0.012–0.047 µm) are far inside the 0.5 µm tolerance.

## The reasoning written with each attempt

### v001
## Diagnosis and plan (first version, no run evidence yet)

- **Where to measure.** At ~100 kx the field is about 0.5 µm. A 5-15 µm height error at a 1° tilt shifts the image by up to ~0.26 µm, which is close to wrapping round. So I measure at a mid magnification near 5 kx (non-LM if possible), where the field is about 10 µm.
- **Choosing the tilt.** The tilt is picked at run time from the measured pixel size. I want 20 µm × sin(a) ≤ 0.3 × field, with a capped at 10°. That keeps the worst-case shift (error plus trial step) well inside the frame.
- **Illumination.** If the beam does not fill the field (dark fraction of a smoothed frame > 5 %), I spread it. I probe `intensity` ±0.15, pick the better direction, and step until the field is lit.
- **Shift measurement.** I flat-field the frames (divide by a heavy blur) and use Hann-windowed, low-pass-weighted phase correlation with parabolic subpixel refinement. Each reading is gated on peak-to-sidelobe ratio (PSR). If the view is weak (a hole), I move the stage 4 µm in x and restart, at most twice.
- **Calibration (3 frames).** Take F_ref at tilt 0, z0. Tilt to +a and read back the real angle; take F_a0, giving shift s0. Make a trial Z step of +5 µm, read back z1; take F_a1, giving s1.
  - k = (s1 - s0)/(z1 - z0) is a signed 2-D vector in px/m, so no sign assumption is needed.
  - Eucentric z is where s = k·z + c crosses zero, from a least-squares fit over all points.
  - The ratio |k|·pix/sin(a) is logged as a sanity check (expec

### v002
## Diagnosis

- **Seed 1 failed on image quality, not on the algorithm.**
  - The skill changed magnification from 98 kx to 7.3 kx. At the default intensity the beam then lit only about 2 % of the field, a disc roughly 1.3 µm wide.
  - It spread the beam to intensity 0.157 to light the 8 µm field. That cut the dose per pixel by a factor of roughly 50–80, so the frames were pure shot noise (the thumbnail has no structure).
  - All three relocations gave PSR of about 6.4, which is the noise floor. The "shifts" (−60,−9), (7,52) and (4,−7) are random.
  - The true error was 14.8 µm, so the real shift should have been about 114 px.
- **Fix: stay at the starting magnification (~100 kx), where the default beam lights the field, and keep the tilts small.**
  - The field is about 0.6 µm. A tilt of about 0.34° (sin ≈ 0.006) keeps the shift for a 25 µm error under a quarter of the field, so there is no wrap.
  - Precision is still about 0.06 µm per pair.
- **Avoid errors from column misalignment.** A beam-tilt misalignment shifts the image whenever Z (and so defocus) changes.
  - Every height reading now comes from a tilt pair taken at constant Z.
  - The sign and scale come from two such pairs at Z values a known Δ apart (Δ = +|h₀ estimate|, at least 3 µm): G = (q₁ − q₀)/Δ. This removes the misalignment term.
- **Stage backlash:** every computation uses tilt and Z readbacks, and each pair uses its own sin(a) − sin(a₀).
- **Refinement:** after the first correction, one tilt pair at a la

### v003
## Diagnosis

1. **Pair 1 (z = 0, tilt 0 → 0.35°) was accurate.** It measured |dz| = 14.77 µm against a true 14.80 µm, with PSR 220. The small-tilt pair at the starting Z is reliable.
2. **The trial Z step broke v002.** After the +14.77 µm step, the true error was 29.57 µm, so the expected shift was about 139 px along the pair-1 direction. The pair measured 75.7 px, rotated about 90°. Pair readings taken far from the start Z cannot be trusted. The fitted G (|G|·pix = 1.55, a large perpendicular part) put the sign the wrong way, and Z went to +6.8 µm.
3. **The refinement round read a confident ~0.** At 3.45° tilt and a 21.6 µm error, the specimen moved about 1000 px, far out of the field. The correlation found a static feature, probably the beam edge, and returned a near-zero shift.

Changes:
- **Sign from seed 1, not a Z step.** The pair-1 shift is projected onto the image direction seed 1 showed for a specimen above eucentric with +tilt, (0.103, −0.995) in (row, col). This direction is an instrument constant. Image direction is measured each run; only the sign comes from the constant.
- **One small tilt for every pair.** It is about 0.47°, sized so even a sign-flipped 30 µm error stays within 0.4 field, so shifts never leave the field.
- **Verification pair at the corrected Z.** It reuses the tilt (frames taken at +a, then 0).
  - Small residual: apply it as a fix.
  - Large residual (sign wrong): fit a line through the two signed readings, move to its zero crossing, and ver

### v004
**Diagnosis.** v003 passed all 6 seeds with 4 frames: pair 1 plus a verification pair. The ground truth shows the verification pair makes the result worse. The metric equals start_um + z_final; for example seed 1 gives 14.799 − 14.922 = −0.123.

| seed | true error (µm) | pair-1 estimate (µm) | error after one shot (µm) | verify "fix" | final error (µm) |
|---|---|---|---|---|---|
| 1 | 14.799 | 14.865 | −0.067 | +0.057, wrong sign | −0.123 |
| 2 | −6.079 | −6.127 | +0.048 | +0.240 | −0.192 |
| 3 | 10.421 | 10.409 | +0.012 | −0.104 | +0.116 |

- **One shot is enough.** Pair 1 alone is accurate to under 0.07 µm, well below the 0.5 µm tolerance. The verification pair works in the weak-signal regime (PSR 9-31, shifts under 1 px) and adds noise.
- **Sign is a stable instrument constant.** The tilt-shift direction matched the built-in reference with cos ≥ 0.99995 on every seed, and no sign flip ever occurred.
- **No wrap risk.** The largest expected shift (~102 px at 15 µm) is far below the 306 px half-field.

**Change.**
- Make it a one-shot correction with 2 frames:
  1. Take pair 1.
  2. Return the tilt to 0.
  3. Move Z by −h0 (with backlash-checked readback).
- Keep the full v003 verify / sign-flip path as a fallback, run only when pair 1 looks suspicious:
  - PSR < 40 (observed 176-308);
  - direction cos < 0.95;
  - shift norm < 8 px while |h0| would be meaningful;
  - |h0| > 22 µm.
- Keep illumination probing and relocation as fallbacks.

### v005
**Diagnosis.** v004 passed all 6 seeds with 2 frames, which is the minimum: one stage-tilt pair is the only way to see the height error. Its residuals were 0.012–0.048 µm against a 0.5 µm tolerance, so the one-shot model (instrument tilt-shift direction, cos > 0.9999 on every seed) is reliable and needs no change. Run time varied from 4.9 to 6.9 s at the same frame count. So what is left beyond the two frames is server load and stage or network round-trips, and only the round-trips can be cut.

Changes are kept small so reliability is not put at risk:
1. **Tilt-back and Z correction in one stage call.** The return to a = 0 and the Z move now go in a single `absolute_move(StagePosition(z=..., a=0))`, followed by one position read. This replaces two moves and two reads. The backlash retry only runs if Z misses by more than 30 nm, and the tilt is re-zeroed separately only if the readback shows it is not ~0.
2. **No redundant reads in `finally`.** The cached tilt and an "intensity changed" flag replace the extra position and intensity reads on the normal path. The safety restore still runs if the skill aborts early.
3. **Logic unchanged.** The whole measurement path and the verification and sign-flip fallback for suspicious pairs (low PSR, odd direction, implausible size) are as in v004.

The expected gain is small, a fraction of a second.

### v006
**Diagnosis.** v005 passed all 6 seeds using 2 frames, and its residuals (0.012–0.047 µm) are far inside the 0.5 µm tolerance.

- **Frames.** Two frames is the floor for this task. The height error only shows up as the image shift between two stage tilts, so one frame cannot measure it. The first frame is already reused as the 0-tilt frame. The Z move and the tilt return already share one stage call.
- **Remaining time.** The run is about 2 × frame time plus a few stage moves and reads, roughly 4 s.
- **What a trim is worth.** Shaving the remaining ~0.05 s of reads changes the score by under 0.001.
- **What would break things.** Cutting a frame would leave the measurement without a second tilt. Dropping the suspicious-case verification would remove the guard against a wrapped or weak correlation. Either costs far more than it saves.

**Change:** none to the measurement or the controller. The only edit is that the starting `optics.intensity` is now read only when the illumination actually needs adjusting, which saves one network read on lit seeds. Otherwise this is v005, kept as the reliable final version.

## Best version of this run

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

## Current general lessons (all tasks, this microscope and API)

- (Built-in general lessons, curated from development runs on the Titan twin and updated by later task runs.
  Task-independent; measurements in a run override them.)
- Frame cost: one BM_CETA frame takes about 1.5-4 s on the twin, depending on server load (~2-2.5 s on the autofocus run).
  - Size and exposure do not change the cost: 128 and 256 px requests still return 512x512 frames in the same time,
    and exposure 0.02-0.2 s costs the same. Only 1024 px is slower.
  - Other calls (lens, aperture, reads) cost ~0.02-0.07 s each. Run time is almost exactly frames x frame time plus ~0.5-1 s.
  - Removing redundant reads, writes or CPU work gives < 0.005 score. Only cutting frames pays.
- Frame economy (confirmed on three tasks: 11 -> 5, 12 -> 2 and 5 -> 1 frames, every seed passing):
  - Every frame must carry new information. Drop guard frames whose effect the logs show is never large enough to matter.
  - Instrument properties come out the same on every seed (lens crossover, intensity pair, Jacobian scale and rotation,
    estimator bias). Build them in as defaults, check them cheaply in the run, and keep the full measurement as a fallback.
  - Ladder that worked, in 3-5 versions:
    1. A robust full-calibration version that logs every instrument quantity.
    2. Defaults, one measured correction, a verification and a blind step.
    3. A one-shot correction when the logged error budget allows it.
  - Reuse frames you already have. The first measured pair usually fixes the correction directly.
- Error budget: infer the hidden metric's scale from the logs (metric value vs your own measured offset). Then:
  - Reconstruct each seed's true offset as final readback minus the final metric. Compare it with every logged estimate
    to get the estimator's bias and spread.
  - Convert the success tolerance into your own units. Accept a blind or one-shot step when the residual
    (default-model error x step length, plus bias spread) is ≤ half the tolerance.
- Sign ambiguity: an unsigned estimator (|x|) becomes signed from a single frame after a known jump larger than the whole
  start-state range of x.
- Constant bias: a symmetric +S/-S pair cancels it in the difference ((E+ - E-)/2). Do not fit a scale from the sum.
  A fitted scale near 1 absorbs the bias and then multiplies a ~1 % error into the result.
- Estimators can return confident-looking false values in their weak-signal regime. Move the setting deliberately into
  the regime where the estimator is reliable, and gate on a quality score (e.g. correlation) rather than trusting it.
- A differential signal with a single setting cannot separate a seed's beam or column misalignment from the quantity
  you want. You need at least two settings (two frames).
- Mechanism positions (`aperture_mechanisms.<name>.position`, Point, m) are set exactly; no backlash was seen.
- Noise vs drift and history:
  - Consecutive frames agree to ~1e-4-3e-4 of the field half-width (hw).
  - Frames at identical settings with different timing or setting history differ by ~3e-3-5e-3 hw.
  - A fixed A-then-B order turns this into a constant bias, and the controller converges cleanly to the wrong point.
  - Fix (17+ seeds): approach every setting from the same side (write value - eps, then value) and cache the last
    written value. Use A-B-A only if A2 - A1 is comparable to the signal.
  - Objective focus (defocus) showed no history effect at the nm level, so a single write is fine there.
- If the error stops shrinking across versions, suspect the measurement (order, drift, history, clipping, estimator bias)
  before the controller.
- Lit-region analysis (beam disc or bright feature), confirmed on two tasks:
  - Gaussian-smooth (sigma 1); background = 1st percentile; plateau = median of the >50 % region; threshold 15-20 %.
  - Keep the largest blob and fill its holes.
  - Reject the frame if nothing is visible (max - bg < 0.5 max), the blob touches the edge, or it covers > 97 % of the field.
- Power spectra of 512 px frames: normalise by the mean, clip at ±5 MAD (tames strong particles), Hann window, FFT,
  radial average. `img.metadata.binary_result.pixel_size.x` gave a usable pixel size.
- Jacobians: never assume a sign or scale you have not measured. Calibrate from probe steps or use a logged default.
  - Refine with Broyden updates, only for moves well above the noise.
  - Limit each step, keep the best point, and revert with a halved step limit on worsening.
- Always keep a full-calibration fallback behind any fast default path. Trigger it on an invalid or weak frame or an
  implausible estimate.
- Restore changed beam settings in `finally`. Print per-frame measurements; the log is the main diagnosis tool.

## Current lessons for `eucentric_height`

(none yet)

---

Rewrite both lesson files. Rules:
- Keep what is still true, correct what this run showed to be wrong, add what this run taught. Merge, don't append
  a diary.
- General lessons: facts about the microscope, the AutoScript API, image analysis and robust procedure design that
  would help on any task (e.g. how a call behaves, units, signs, timing, what made a procedure robust).
- Task lessons: what worked and what failed for `eucentric_height`, with the reason, and the procedure that worked (as steps,
  not code), including measured scales that are properties of the instrument.
- Never include seed numbers or values that only describe one seed's starting state; lessons must hold on any seed.
- Mark anything not yet confirmed by a passing run as "(unconfirmed)".
- At most ~40 lines per file, plain markdown bullets.

Answer with exactly two fenced blocks, in this order:

```general
...
```

```task
...
```
