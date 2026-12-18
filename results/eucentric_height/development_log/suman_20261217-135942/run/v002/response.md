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
- **Refinement:** after the first correction, one tilt pair at a larger tilt (bounded so the expected residual cannot wrap) measures the residual precisely. A blind Z fix follows, and the tilt returns to 0.
- **Weak correlation (PSR below 8):** relocate by 1.5 µm and retake the pair at the same Z.
- **Budget:** about 6 frames. Illumination is only adjusted if the first frame is not lit.

```python
"""Eucentric height for the TEM twin: tilt-pair image shifts at the starting (high) magnification, signed and
scaled with two constant-Z tilt pairs a known Z step apart (immune to defocus-induced image shift), then refined
with one larger-tilt pair and a blind Z fix."""
import math
import time
import numpy as np
from scipy.ndimage import gaussian_filter
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point, StagePosition

SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Find the eucentric stage height from image shifts between small stage tilts at constant Z, "
                        "signed by a second pair after a known Z step, refined at a larger tilt, and set stage Z.",
         "parameters": {"dz_design_um": 25.0, "wrap_frac": 0.25, "max_tilt_deg": 5.0, "psr_min": 8.0,
                        "min_step_um": 3.0, "max_step_um": 20.0, "relocate_um": 1.5, "max_rounds": 3,
                        "accept_um": 1.0, "exposure": 0.1}}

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


def _move_z(st, target, tol=30e-9):
    st.absolute_move(StagePosition(z=float(target)))
    z = float(st.position.z)
    for _ in range(2):
        if abs(z - target) <= tol:
            break
        st.absolute_move(StagePosition(z=float(target - 0.5e-6)))
        st.absolute_move(StagePosition(z=float(target)))
        z = float(st.position.z)
    return z


def _move_a(st, a):
    st.absolute_move(StagePosition(a=float(a)))
    return float(st.position.a)


def _ensure_lit(ctx, m, raw, log):
    d0 = _dark_frac(raw)
    i0 = float(m.optics.intensity)
    print(f"illum: dark_frac={d0:.3f} intensity={i0:.4f}")
    log["dark_frac_start"] = d0
    if d0 < 0.05:
        return raw
    best = (d0, i0, raw)
    for step in (0.03, 0.06, 0.1, 0.15):
        improved = False
        for s in (+step, -step):
            iv = min(max(i0 + s, 0.0), 1.0)
            m.optics.intensity = iv
            r = ctx.frame()
            d = _dark_frac(r)
            print(f"illum probe: intensity={iv:.4f} dark_frac={d:.3f}")
            if d < best[0]:
                best = (d, iv, r)
                improved = True
            if d < 0.05:
                break
        if best[0] < 0.05:
            break
        if not improved and step >= 0.1:
            break
    m.optics.intensity = best[1]
    log["intensity_used"] = best[1]
    print(f"illum chosen: intensity={best[1]:.4f} dark_frac={best[0]:.3f}")
    if best[1] == float(m.optics.intensity) and best[2] is not None:
        return ctx.frame() if best[2] is not r else best[2]
    return ctx.frame()


def run(microscope, dz_design_um=25.0, wrap_frac=0.25, max_tilt_deg=5.0, psr_min=8.0, min_step_um=3.0,
        max_step_um=20.0, relocate_um=1.5, max_rounds=3, accept_um=1.0, exposure=0.1):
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
    state = {"a": float(p0.a), "reloc": 0}
    try:
        if abs(state["a"]) > 1e-4:
            state["a"] = _move_a(st, 0.0)
        ref0 = ctx.frame()
        ref0 = _ensure_lit(ctx, m, ref0, log)
        pix = ctx.pix
        field = pix * _N
        log["pixel_nm"] = pix * 1e9
        sin_small = wrap_frac * field / (dz_design_um * 1e-6)
        sin_small = min(max(sin_small, math.sin(math.radians(0.2))), math.sin(math.radians(3.0)))
        a_small = math.asin(sin_small)
        print(f"pix={pix*1e9:.3f}nm field={field*1e6:.3f}um small tilt={math.degrees(a_small):.3f}deg")
        log["small_tilt_deg"] = math.degrees(a_small)
        cached = {"frame0": ref0}

        def relocate():
            state["reloc"] += 1
            if abs(state["a"]) > 1e-4:
                state["a"] = _move_a(st, 0.0)
            k = state["reloc"]
            dx = relocate_um * 1e-6 * ((k + 1) // 2) * (1 if k % 2 else -1)
            st.absolute_move(StagePosition(x=float(x_base + dx)))
            print(f"relocate: x={float(st.position.x)*1e6:.3f}um")

        def pair(a_t, tries=4):
            """Tilt pair at current z: frames at tilt ~0 and at a_t. Returns q = shift/(sin a - sin a0) (px)."""
            for t in range(tries):
                if abs(state["a"]) < 1e-4 or cached.get("frame0") is not None:
                    # order: 0 then a
                    if cached.get("frame0") is not None:
                        f0 = cached.pop("frame0")
                    else:
                        f0 = ctx.frame()
                    s0 = math.sin(state["a"])
                    state["a"] = _move_a(st, a_t)
                    fa = ctx.frame()
                    sa = math.sin(state["a"])
                else:
                    # order: a then 0
                    state["a"] = _move_a(st, a_t)
                    fa = ctx.frame()
                    sa = math.sin(state["a"])
                    state["a"] = _move_a(st, 0.0)
                    f0 = ctx.frame()
                    s0 = math.sin(state["a"])
                sh, q = _shift(f0, fa)
                ds = sa - s0
                z = float(st.position.z)
                print(f"pair z={z*1e6:.3f}um a0={math.degrees(math.asin(s0)):.4f} a={math.degrees(math.asin(sa)):.4f}deg "
                      f"shift=({sh[0]:.2f},{sh[1]:.2f})px psr={q:.1f}")
                if q >= psr_min and abs(ds) > 1e-5:
                    return sh / ds, q, z, ds
                print("weak correlation -> relocate")
                relocate()
            raise RuntimeError("no usable correlation after relocations")

        # --- pair 1 at z0 ---
        q0, ps0, z0, ds0 = pair(a_small)
        h0_abs = float(np.hypot(*q0)) * pix
        print(f"|h0| (nominal scale) ~ {h0_abs*1e6:.2f}um")
        step = min(max(h0_abs, min_step_um * 1e-6), max_step_um * 1e-6)
        # --- Z step, pair 2 ---
        z1 = _move_z(st, z0 + step)
        q1, ps1, z1, ds1 = pair(a_small)
        G = (q1 - q0) / (z1 - z0)
        GG = float(G @ G)
        ratio = math.sqrt(GG) * pix
        h0 = float(q0 @ G) / GG
        perp = float(abs(q0[0] * G[1] - q0[1] * G[0]) / math.sqrt(GG)) * pix
        ze = z0 - h0
        print(f"G=({G[0]*1e-6:.3f},{G[1]*1e-6:.3f})px/um |G|*pix={ratio:.3f} h0={h0*1e6:+.3f}um "
              f"perp={perp*1e6:.3f}um z_euc_est={ze*1e6:.3f}um")
        log.update({"G_ratio": ratio, "h0_um": h0 * 1e6, "step_um": (z1 - z0) * 1e6, "perp_um": perp * 1e6})
        plausible = 0.6 < ratio < 1.7
        if not plausible:
            print("WARNING: scale implausible; using nominal magnitude with measured direction")
            G = G / math.sqrt(GG) / pix
            GG = float(G @ G)
            h0 = float(q0 @ G) / GG
            ze = z0 - h0
        bound = 0.3 * abs(h0) + 0.5e-6 if plausible else 0.6 * abs(h0) + 1e-6
        # --- refinement rounds ---
        z_cur = _move_z(st, ze)
        rounds = []
        for rd in range(int(max_rounds)):
            s2 = min(wrap_frac * field / bound, math.sin(math.radians(max_tilt_deg)))
            s2 = max(s2, sin_small)
            q3, ps3, z_meas, ds3 = pair(math.asin(s2))
            h3 = float(q3 @ G) / GG
            z_cur = _move_z(st, z_meas - h3)
            print(f"round{rd}: tilt={math.degrees(math.asin(s2)):.2f}deg resid={h3*1e6:+.3f}um -> z={z_cur*1e6:.3f}um")
            rounds.append({"tilt_deg": math.degrees(math.asin(s2)), "resid_um": h3 * 1e6, "psr": ps3,
                           "z_after_um": z_cur * 1e6})
            if abs(h3) < accept_um * 1e-6 or abs(h3) < 0.5 * bound:
                break
            bound = 0.3 * abs(h3) + 0.5e-6
        log["rounds"] = rounds
        if abs(state["a"]) > 1e-4:
            state["a"] = _move_a(st, 0.0)
        z_fin = float(st.position.z)
        log["z_final_um"] = z_fin * 1e6
        log["z_move_total_um"] = (z_fin - z_start) * 1e6
        log["tilt_final_deg"] = math.degrees(state["a"])
        log["relocations"] = state["reloc"]
    finally:
        try:
            if abs(float(st.position.a)) > 1e-4:
                _move_a(st, 0.0)
        except Exception:
            pass
        try:
            if abs(float(m.optics.intensity) - int0) > 1e-9:
                m.optics.intensity = int0
        except Exception:
            pass
    log["frames"] = ctx.frames
    log["seconds"] = time.time() - t0
    print(f"done: z={log.get('z_final_um', float('nan')):.3f}um frames={ctx.frames} time={log['seconds']:.1f}s")
    return log
```