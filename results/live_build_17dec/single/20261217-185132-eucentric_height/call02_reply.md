The evidence fixes the physics at 20 kx. The image shift equals (height error) × Δsin(tilt), along the same image line as +Y, with the same direction and sign on both starts. Z moves are exact, and lens changes do not move the picture. Lowering C2 intensity by 0.1 lights the whole view.

**Design**
1. **Coarse step:** compare tilts of 0° and 1°, which is safe from wrap-around to about 80 µm, then correct Z.
2. **Fine step:** compare +3° and −3°. Symmetric tilts cancel the cosine shift from an off-axis Y position. The lens is offset by +8 µm, because the specimen is nearly in focus at eucentric height and would lose contrast.
3. **Verification:** the fine reading must be clean and below 1 µm. That small residual is then removed as the last step.

If correlation is weak, the skill changes defocus or moves to a new area. If the direction or convergence looks wrong, it recalibrates with a Y step. On failure it restores Z and returns `verified: False`.

```python
SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Eucentric height from image shift under small stage tilts at 20 kx: "
                        "coarse 0/1 deg, then symmetric +-3 deg with defocus contrast",
         "parameters": {}}
import time, math
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

Q_MIN = 8.0          # correlation peak height in robust sigmas
CLIP = 8000.0 * 64   # camera limit at 512 px


def prep(d):
    bg = ndi.gaussian_filter(d, 25)
    h = ndi.gaussian_filter(d, 1.0) / np.maximum(bg, 1.0) - 1
    s = h.std()
    h = np.clip(h, -5 * s, 5 * s)
    w = np.hanning(d.shape[0])
    return (h - h.mean()) * np.outer(w, w)


def corr(a, b):
    """Shift (x, y) in pixels of picture b against a, and the peak quality."""
    A, B = np.fft.fft2(prep(a)), np.fft.fft2(prep(b))
    X = B * np.conj(A)
    c = np.real(np.fft.ifft2(X / (np.abs(X) ** 0.5 + 1e-12)))
    n = c.shape[0]
    iy, ix = np.unravel_index(np.argmax(c), c.shape)
    med = np.median(c)
    q = (c[iy, ix] - med) / (1.4826 * np.median(np.abs(c - med)) + 1e-12)

    def sub(lo, mid, hi):
        den = lo - 2 * mid + hi
        return 0.0 if den >= 0 else float(np.clip(0.5 * (lo - hi) / den, -0.5, 0.5))

    fx = sub(c[iy, ix - 1], c[iy, ix], c[iy, (ix + 1) % n])
    fy = sub(c[iy - 1, ix], c[iy, ix], c[(iy + 1) % n, ix])
    s = np.array([(ix + n // 2) % n - n // 2 + fx, (iy + n // 2) % n - n // 2 + fy])
    return s, float(q)


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    foc = m.optics.focusing.tem
    st = m.specimen.stage
    p0 = st.position
    z0, a0 = p0.z, p0.a
    i0 = float(m.optics.intensity)
    def0 = float(foc.defocus)
    mag0 = m.optics.magnification.value
    log = []
    # u: image direction of a +Y stage step at 20 kx (logged default)
    state = {"exp": 2.0, "px": 5.872e-9, "u": np.array([-0.995, 0.10])}

    def grab():
        for _ in range(3):
            r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, state["exp"])
            d = np.asarray(r.data, float)
            state["px"] = r.metadata.binary_result.pixel_size.x
            top = float(np.percentile(d, 99.5))
            if top > 0.93 * CLIP and state["exp"] > 0.002:
                state["exp"] = max(0.001, state["exp"] * (0.5 if top < 0.99 * CLIP else 0.2))
                continue
            break
        return d

    def light():
        """Spread the beam until the whole view is evenly lit."""
        best = None
        for di in (-0.1, -0.15, 0.15, 0.2, -0.25, 0.35):
            iv = i0 + di
            if not 0 <= iv <= 1:
                continue
            m.optics.intensity = iv
            state["exp"] = 2.0
            d = grab()
            k = d.reshape(8, 64, 8, 64).mean(axis=(1, 3))
            even = k.min() / max(k.max(), 1.0)
            if k.mean() < 1000:
                even = 0.0
            if best is None or even > best[0]:
                best = (even, iv, state["exp"], d)
            if even > 0.7:
                break
        if best is None:
            return None, 0.0
        m.optics.intensity = best[1]
        state["exp"] = best[2]
        mean = float(best[3].mean())
        if 0 < mean < 0.2 * CLIP:
            state["exp"] = min(10.0, state["exp"] * 0.5 * CLIP / mean)
        return best[3], best[0]

    def tilt(deg):
        st.absolute_move(StagePosition(a=math.radians(deg)))
        return st.position.a

    def measure(d1, d2, lens, first=None):
        """Height error (m) from pictures at two tilts. None if unreliable."""
        for k in range(4):
            if k == 1:
                first = None
                lens = lens - 16e-6 if lens > 0 else lens + 8e-6
            elif k >= 2:
                first = None
                st.relative_move(StagePosition(x=1.5e-6))
            foc.defocus = def0 + lens
            if first is not None:
                im1, a1 = first, st.position.a
            else:
                a1 = tilt(d1)
                im1 = grab()
            a2 = tilt(d2)
            im2 = grab()
            s, q = corr(im1, im2)
            par = float(np.dot(s, state["u"]))
            perp = float(abs(s[0] * state["u"][1] - s[1] * state["u"][0]))
            ds = math.sin(a2) - math.sin(a1)
            good = q > Q_MIN and abs(ds) > 1e-3
            err = par * state["px"] / ds if good else None
            log.append([round(d1, 2), round(d2, 2), round(float(s[0]), 2),
                        round(float(s[1]), 2), round(q, 1),
                        None if err is None else round(err * 1e6, 3)])
            if good:
                return err, perp > 3 + 0.3 * abs(par)
        return None, True

    def calibrate():
        """Image direction of +Y; only the direction of the step is used."""
        for step in (3e-7, 5e-7):
            im1 = grab()
            st.relative_move(StagePosition(y=step))
            im2 = grab()
            s, q = corr(im1, im2)
            n = float(np.hypot(s[0], s[1]))
            log.append(["cal", round(float(s[0]), 2), round(float(s[1]), 2), round(q, 1)])
            if q > Q_MIN and n > 8:
                state["u"] = s / n
                return True
        return False

    def move_z(err):
        target = st.position.z - err
        target = min(max(target, z0 - 1.5e-4), z0 + 1.5e-4)
        st.absolute_move(StagePosition(z=target))

    verified = False
    residual = None
    message = ""
    try:
        v = list(m.optics.magnification.available_values)
        idx = [i for i, x in enumerate(v) if "LM" not in str(x.objective_lens_mode)]
        sel = min(idx, key=lambda i: abs(v[i].nominal - 20000))
        m.optics.magnification.value = v[sel]
        first, even = light()
        if even < 0.3:
            message = "field not evenly lit"
        base = math.degrees(a0)
        if abs(base) > 0.2:
            first = None
        for rnd in range(3):
            if first is None:
                err, odd = measure(0.0, 1.0, 8e-6 if rnd else 0.0)
            else:
                err, odd = measure(0.0, 1.0, 0.0, first)
            first = None
            if err is None:
                message = "no reliable coarse shift"
                continue
            if odd:
                # shift is not along the expected line: measure the line and repeat
                calibrate()
                err, odd = measure(0.0, 1.0, 0.0)
                if err is None or odd:
                    message = "shift direction inconsistent"
                    continue
            move_z(err)
            sgn = 1
            for _ in range(3):
                e, odd = measure(3.0 * sgn, -3.0 * sgn, 8e-6)
                sgn = -sgn
                if e is None or odd or abs(e) > 6e-6:
                    break
                move_z(e)
                if abs(e) < 1e-6:
                    verified = True
                    residual = e
                    break
            if verified:
                message = "ok"
                break
            message = "fine measurement did not converge"
            calibrate()
    except Exception as ex:
        verified = False
        message = "error: " + str(ex)[:200]
    finally:
        if not verified:
            st.absolute_move(StagePosition(z=z0))
        st.absolute_move(StagePosition(a=a0))
        foc.defocus = def0
        m.optics.intensity = i0
        m.optics.magnification.value = mag0

    return {"verified": bool(verified), "message": message,
            "z_change_um": round((st.position.z - z0) * 1e6, 3),
            "last_correction_um": None if residual is None else round(residual * 1e6, 3),
            "u": [round(float(x), 3) for x in state["u"]],
            "exposure_s": state["exp"], "log": log, "time_s": round(time.time() - t0, 1)}
```