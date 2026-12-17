**Cause of the failures**
- v02 never ran, because the rule checker rejects `setattr`. I replaced those calls with plain assignments.
- In e01 seed 1, tilting gave a (0, 0) shift with a very strong peak. This was the rim of the beam in an image corner, not the specimen. Its contrast grew with defocus, then dropped once the mask caught the rim.
- v02 could still let that rim through, since it accepted a 30 % intensity dip.

**Evidence for the method**
- In both seeds, the tilt shift matches height error × sin(tilt) once the rim is masked out.
- The sign also agrees with v02's starting assumption, and the skill still checks it at run time.

**Changes**
- The evenly lit test and the mask are stricter (0.85), and the image corners are tapered out.
- Spreading the beam stops if it no longer improves evenness.
- `verified` still requires a seen Z response and a residual below 0.2 um at ±12°.

```python
SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Centre and spread the beam, then null the image shift between symmetric "
                        "alpha tilts of growing size by moving Z; sign of Z checked at run time.",
         "parameters": {}}

import math
import time
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    log = []
    opt = m.optics
    defl = opt.deflectors
    stage = m.specimen.stage

    def grab(exp):
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, exp)
        return (np.asarray(r.data, dtype=float),
                float(r.metadata.binary_result.pixel_size.x) * 1e9)

    vals = list(opt.magnification.available_values)
    noms = [float(v.nominal) for v in vals]
    mag0 = float(opt.magnification.value.nominal)

    def setmag(target):
        i = int(np.argmin([abs(math.log(max(n, 1.0) / target)) for n in noms]))
        opt.magnification.value = vals[i]

    p0 = stage.position
    x0, y0, z0, a0 = float(p0.x), float(p0.y), float(p0.z), float(p0.a)
    d0 = float(opt.focusing.tem.defocus)
    i0 = float(opt.intensity)
    b = defl.beam_shift
    bs0 = (float(b.x), float(b.y))

    # ---------------------------------------------------------- illumination
    def look():
        """Beam at low magnification: (visible, width, centre in nm)."""
        a, px = grab(0.1)
        s = ndi.gaussian_filter(a, 3)
        hi = float(np.percentile(s, 99.9))
        if hi < 40:
            return False, 0.0, np.zeros(2)
        mask = s > 0.4 * hi
        yy, xx = np.nonzero(mask)
        n = a.shape[0]
        c = np.array([xx.mean() - n / 2, yy.mean() - n / 2]) * px
        return True, math.sqrt(float(mask.mean())), c

    state = {"J": np.array([[1.0, 0.0], [0.0, -1.0]])}

    def shift_beam(v_nm):
        q = defl.beam_shift
        defl.beam_shift = Point(float(q.x) + float(v_nm[0]) * 1e-9,
                                float(q.y) + float(v_nm[1]) * 1e-9)

    def centre(cur, tol, tries=3):
        measured = False
        for _ in range(tries):
            vis, w, c = cur
            r = float(np.hypot(c[0], c[1]))
            if not vis or r < tol:
                break
            d = -np.linalg.solve(state["J"], c)
            shift_beam(d)
            new = look()
            if new[0] and np.hypot(new[2][0], new[2][1]) < 0.6 * r:
                cur = new
                continue
            shift_beam(-d)
            if measured:
                break
            measured = True
            cols = []
            for e in (np.array([500.0, 0.0]), np.array([0.0, 500.0])):
                shift_beam(e)
                t = look()
                shift_beam(-e)
                cols.append((t[2] - c) / 500.0)
            J = np.array(cols).T
            if abs(np.linalg.det(J)) < 0.1:
                break
            state["J"] = J
        return cur

    def set_c2(v):
        v = min(1.0, max(0.0, v))
        opt.intensity = v
        return v

    def illuminate():
        setmag(7300)
        c2 = i0
        cur = look()
        if not cur[0]:
            for dv in (-0.1, 0.1, -0.2, 0.2):
                c2 = set_c2(i0 + dv)
                cur = look()
                if cur[0]:
                    break
            if not cur[0]:
                return False
        cur = centre(cur, 400.0)
        goal = 0.88
        direction = -1.0
        if cur[1] < 0.8:
            step = -0.08
            flipped = False
            for _ in range(7):
                old_w, old_c = cur[1], c2
                c2 = set_c2(c2 + step)
                new = look()
                dv = c2 - old_c
                if abs(dv) < 1e-6:
                    break
                if (not new[0] or new[1] <= old_w) and not flipped:
                    flipped = True          # wrong side of the crossover
                    c2 = set_c2(old_c)
                    step = -step
                    continue
                cur = new
                if cur[1] < 0.75:
                    cur = centre(cur, 400.0, 2)
                direction = 1.0 if dv > 0 else -1.0
                if cur[1] >= 0.8:
                    break
                slope = max((new[1] - old_w) / abs(dv), 1.0)
                step = direction * min(0.12, max(0.015, (goal - cur[1]) / slope))
        cur = centre(cur, 500.0, 2)
        setmag(20000)
        prev = None
        med = 0.0
        for _ in range(5):
            a, _px = grab(0.2)
            s = ndi.gaussian_filter(a, 5)
            med = float(np.median(s))
            flat = float(s.min()) / max(med, 1e-9)
            log.append(["light", round(c2, 3), round(med), round(flat, 2)])
            if med > 100 and flat > 0.85:
                return True
            if prev is not None and prev[2] > 100 and flat < prev[1] + 0.02:
                # spreading does not help: the dip belongs to the specimen
                set_c2(prev[0])
                return True
            prev = (c2, flat, med)
            c2 = set_c2(c2 + direction * 0.04)
        return med > 100

    # ---------------------------------------------------------- image shift
    def prep(a):
        n = a.shape[0]
        s = ndi.gaussian_filter(a, 5)
        ok = s > 0.85 * np.median(s)
        # ignore small dark specimen features, keep large unlit regions out
        ok = ndi.binary_closing(np.pad(ok, 12, mode="edge"),
                                iterations=8)[12:-12, 12:-12]
        if ok.all():
            w = np.ones_like(a)
        else:
            w = np.clip((ndi.distance_transform_edt(ok) - 40) / 15.0, 0, 1)
        # the rim of the beam reaches the image corners first
        yy, xx = np.mgrid[0:n, 0:n]
        rad = np.hypot(xx - n / 2, yy - n / 2)
        w = w * np.clip((0.65 * n - rad) / 20.0, 0, 1)
        bg = np.maximum(ndi.gaussian_filter(a, 15), 1.0)
        d = ndi.gaussian_filter(a, 1.5) / bg - 1.0
        sel = w > 0.5
        if sel.sum() < 20000:
            return None, 0.0
        d = d - d[sel].mean()
        sd = float(d[sel].std())
        d = np.clip(d, -6 * sd, 6 * sd) * w
        return d, sd

    def corr(a1, a2, px):
        A, _s = prep(a1)
        B, _s = prep(a2)
        if A is None or B is None:
            return None
        n = A.shape[0]
        F = np.conj(np.fft.rfft2(A, (2 * n, 2 * n))) * np.fft.rfft2(B, (2 * n, 2 * n))
        c = ndi.gaussian_filter(np.fft.fftshift(np.fft.irfft2(F, (2 * n, 2 * n))), 1)
        iy, ix = np.unravel_index(int(np.argmax(c)), c.shape)
        pk = float(c[iy, ix])
        sd = float(c.std()) + 1e-30
        c2 = c.copy()
        c2[max(0, iy - 15):iy + 16, max(0, ix - 15):ix + 16] = -1e30
        second = float(c2.max())
        good = pk > 7.5 * sd and pk > 1.3 * second
        return np.array([ix - n, iy - n], float) * px, good, pk / sd, second / sd

    def pick_focus(amp):
        """Particles need a large defocus here; take the side with more contrast."""
        best = None
        for s in (-1, 1):
            v = d0 + s * amp * 1e-6
            try:
                opt.focusing.tem.defocus = v
            except Exception:
                continue
            a, _px = grab(0.5)
            c = prep(a)[1]
            if best is None or c > best[0]:
                best = (c, v)
        if best is not None:
            opt.focusing.tem.defocus = best[1]
            log.append(["focus", round(best[1] * 1e6, 1), round(best[0], 4)])

    axis = {"u": np.array([0.995, -0.1]), "g": 1.0}

    def measure(deg, exp):
        """Z move (um) that would null the tilt shift, or None without a signal."""
        al = math.radians(deg)
        stage.absolute_move(StagePosition(a=-al))
        a1, px = grab(exp)
        stage.absolute_move(StagePosition(a=al))
        a2, px = grab(exp)
        r = corr(a1, a2, px)
        if r is None:
            return None
        S, good, pk, sec = r
        log.append(["tilt", deg, [round(float(S[0])), round(float(S[1]))],
                    round(pk, 1), round(sec, 1)])
        if not good:
            return None
        size = float(np.hypot(S[0], S[1]))
        sgn = 1.0 if float(np.dot(S, axis["u"])) >= 0 else -1.0
        if size > 150:
            axis["u"] = sgn * S / size
        return axis["g"] * sgn * size / (2 * math.sin(al)) * 1e-3

    # ---------------------------------------------------------- main loop
    verified = False
    residual = None
    responded = False
    error = None
    try:
        lit = illuminate()
        if lit:
            z = z0
            angles = (0.5, 4.0, 12.0)
            tol = (3.0, 0.6, 0.4)
            level = 0
            last = None          # (need before the move, move), um
            fails = 0
            exp = 0.5
            pick_focus(35.0)
            while time.time() - t0 < 140 and fails < 8:
                need = measure(angles[level], exp)
                if need is None:
                    fails += 1
                    if level > 0:
                        level -= 1
                        continue
                    # new area, other defocus, more dose
                    k = fails
                    stage.absolute_move(StagePosition(
                        x=x0 + 1.2e-6 * math.cos(2.4 * k) * math.sqrt(k),
                        y=y0 + 1.2e-6 * math.sin(2.4 * k) * math.sqrt(k)))
                    exp = 1.0
                    pick_focus(35.0 if k % 2 == 0 else 55.0)
                    continue
                if last is not None and abs(last[1]) > 1.0:
                    change = last[0] - need
                    lim = 0.3 * abs(last[1]) + tol[level]
                    dplus = abs(change - last[1])
                    dminus = abs(change + last[1])
                    if dplus <= lim and dplus <= dminus:
                        responded = True
                    elif dminus <= lim:
                        axis["g"] = -axis["g"]
                        need = -need
                        responded = True
                    else:
                        # pattern does not follow the specimen: do not trust it
                        fails += 1
                        log.append(["inconsistent", round(last[0], 2),
                                    round(last[1], 2), round(need, 2)])
                        last = None
                        responded = False
                        if level > 0:
                            level = 0
                        else:
                            stage.absolute_move(StagePosition(
                                x=x0 + 1.5e-6 * math.cos(2.4 * fails),
                                y=y0 + 1.5e-6 * math.sin(2.4 * fails)))
                            pick_focus(45.0)
                        continue
                residual = need
                if level == 2 and abs(need) < 0.2:
                    if responded:
                        verified = True
                        break
                    dz = 4.0             # nothing has moved yet: test the Z response
                    level = 1
                else:
                    dz = need
                    if level == 0:
                        level = 0 if abs(need) > 55 else 1
                    elif level == 1:
                        level = 2 if abs(need) < 8 else 1
                znew = z + dz * 1e-6
                if abs(znew - z0) > 200e-6:
                    fails += 1
                    last = None
                    level = 0
                    continue
                stage.absolute_move(StagePosition(z=znew))
                z = znew
                last = (need, dz)
                log.append(["z", round(z * 1e6, 3)])
                if abs(dz) > 8:
                    pick_focus(35.0)     # the height change also changed the defocus
        else:
            error = "no usable illumination"
    except Exception as e:
        error = repr(e)[:200]

    # ---------------------------------------------------------- leave it tidy
    def safe(fn):
        try:
            fn()
        except Exception as e:
            log.append(["restore", repr(e)[:80]])

    def restore_tilt():
        stage.absolute_move(StagePosition(a=a0))

    def restore_focus():
        opt.focusing.tem.defocus = d0

    def restore_stage():
        stage.absolute_move(StagePosition(x=x0, y=y0, z=z0))

    def restore_c2():
        opt.intensity = i0

    def restore_beam():
        defl.beam_shift = Point(bs0[0], bs0[1])

    def restore_mag():
        setmag(mag0)

    safe(restore_tilt)
    safe(restore_focus)
    if not verified:
        safe(restore_stage)
        safe(restore_c2)
        safe(restore_beam)
    safe(restore_mag)

    return {"verified": bool(verified),
            "z_um": float(stage.position.z) * 1e6,
            "residual_um": None if residual is None else round(float(residual), 3),
            "z_response_seen": bool(responded),
            "error": error,
            "time_s": round(time.time() - t0, 1),
            "log": log}
```