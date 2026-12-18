**Diagnosis**
- **Empty views:** they measure std/mean ≈ 0.0099 at 58,000 counts, which is 2.4 times pure shot noise. My limit was 2.0, so no hole was ever recognised and each one cost 3 to 6 images.
- **SrTiO3:** the search never got further than about 1 µm, while the material is 10 to 32 µm away.
- **MgO seed 1:** the cubes' own spectrum, which does not change with defocus, biased weak ring fits (scores 0.64). Both sides read 1510 nm when the true values were 1440 and 1565.

**Repair**
- The empty limit is now 2.8, so a hole costs one image.
- If nearby views are empty, a widened beam at about 7300x walks in one direction until material covers the centre.
- A second fit removes the spectrum common to all images at a place. Weak ring fits need an extra image pair and agreement between independent subsets.

The low-magnification detection and the focus on SrTiO3 are untested. The returned `survey` field will show what the walk saw.

```python
import time
import numpy as np
from scipy.ndimage import (binary_erosion, binary_fill_holes, gaussian_filter,
                           gaussian_filter1d, label)
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Signed defocus from joint Thon ring fits at known lens steps, with "
                        "the fixed specimen spectrum removed, a symmetric check, and a "
                        "low magnification walk to material when the view is empty",
         "parameters": {}}

NB = 256                                  # bins, linear in k^2
FIRST = NB // 25                          # lowest bins are not used
STEP = 5.0
GRID = np.arange(0.0, 9000.0 + STEP, STEP)     # |defocus| in nm
DGRID = np.arange(-5500.0, 5501.0, 10.0)       # signed defocus in nm
TIME_BUDGET_S = 50.0
EMPTY_LIMIT = 2.8        # an empty view has 2.4 times pure shot noise (camera)
CLIP_512 = 8000.0 * 64


def wavelength_nm(volts):
    return 1.226426 / np.sqrt(volts * (1.0 + 0.978476e-6 * volts))


def detrend(y):
    y = y - gaussian_filter1d(y, NB / 12.0, axis=-1)
    y = y[..., FIRST:]
    return y - y.mean(axis=-1, keepdims=True)


def ring_profile(img, px_nm):
    """Detrended log power against k^2."""
    a = np.asarray(img, dtype=float)
    n = min(a.shape)
    a = a[:n, :n]
    w = np.hanning(n)
    a = (a - a.mean()) * np.outer(w, w)
    p = np.abs(np.fft.fft2(a)) ** 2
    f = np.fft.fftfreq(n, px_nm)
    k2 = f[:, None] ** 2 + f[None, :] ** 2
    kmax2 = (0.5 / px_nm) ** 2
    idx = (k2 / kmax2 * NB).astype(int)
    ok = idx < NB
    s = np.bincount(idx[ok], weights=p[ok], minlength=NB)
    c = np.bincount(idx[ok], minlength=NB)
    return detrend(np.log(s / np.maximum(c, 1) + 1e-9))


class Fitter:
    def __init__(self, lam):
        self.lam = lam
        self.cache = {}

    def templates(self, px_nm):
        key = round(px_nm, 5)
        if key not in self.cache:
            k2 = (np.arange(NB) + 0.5) / NB * (0.5 / px_nm) ** 2
            t = detrend(-np.cos(2 * np.pi * self.lam * GRID[:, None] * k2[None, :]))
            norm = t / np.sqrt((t * t).sum(axis=1, keepdims=True) + 1e-12)
            self.cache[key] = (t, norm)
        return self.cache[key]

    def curve(self, y, px_nm):
        """Correlation of one profile with every |defocus|."""
        c = self.templates(px_nm)[1] @ (y / np.sqrt((y * y).sum() + 1e-12))
        return np.where(GRID >= 300.0, c, 0.0)

    def plain(self, shots, px_nm):
        """Sum of the single image correlations; shots = [(offset, profile)]."""
        total = np.zeros_like(DGRID)
        for off, y in shots:
            total += np.interp(np.abs(DGRID + off), GRID, self.curve(y, px_nm),
                               left=0.0, right=0.0)
        return best_of(total / len(shots))

    def static_free(self, shots, px_nm):
        """Joint fit after removing what is common to all images, which is
        the spectrum of the specimen itself and does not move with defocus."""
        t = self.templates(px_nm)[0]
        ys = np.array([y for _, y in shots])
        ys = ys - ys.mean(axis=0)
        stack = []
        for off, _ in shots:
            i = np.rint(np.abs(DGRID + off) / STEP).astype(int)
            stack.append(t[np.clip(i, 0, len(GRID) - 1)])
        ts = np.array(stack)
        ts = ts - ts.mean(axis=0)
        num = np.einsum("idk,ik->d", ts, ys)
        den = np.sqrt((ts * ts).sum(axis=(0, 2)) * (ys * ys).sum() + 1e-12)
        return best_of(num / den)


def best_of(score):
    i = int(np.argmax(score))
    far = np.abs(DGRID - DGRID[i]) > 400
    return float(DGRID[i]), float(score[i]), float(score[far].max())


def is_empty(img):
    """True when the view holds little more than camera noise."""
    a = np.asarray(img, dtype=float)
    mean = float(a.mean())
    if mean < 20:
        return True
    r = a - gaussian_filter(a, min(a.shape) / 25.0)
    return float(r.std()) / mean < EMPTY_LIMIT / np.sqrt(mean)


def lit_interior(a):
    """Evenly lit part of the picture, well inside the beam edge."""
    s = gaussian_filter(a, 3)
    lit = s > 0.5 * np.percentile(s, 97)
    lab, n = label(lit)
    if n == 0:
        return np.zeros(a.shape, bool)
    sizes = np.bincount(lab.ravel())
    sizes[0] = 0
    lit = binary_fill_holes(lab == int(np.argmax(sizes)))
    return binary_erosion(lit, iterations=18, border_value=0)


def texture(a):
    """Local variance of fine detail in units of the local mean."""
    hp = a - gaussian_filter(a, 4)
    return gaussian_filter(hp * hp, 8) / np.maximum(gaussian_filter(a, 8), 1.0)


def run(microscope, **params):
    m = microscope
    foc = m.optics.focusing.tem
    t0 = time.time()
    start_lens = float(foc.defocus)
    p0 = m.specimen.stage.position
    x0, y0 = float(p0.x), float(p0.y)
    fitter = Fitter(wavelength_nm(float(m.optics.acceleration_voltage.value)))
    log, survey_log = [], []
    state = {"images": 0, "expo": 1.0, "moved": False, "empty": 0}

    def left():
        return TIME_BUDGET_S - (time.time() - t0)

    def grab(size, expo):
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, expo)
        state["images"] += 1
        a = np.asarray(r.data, dtype=float)
        return a, float(r.metadata.binary_result.pixel_size.x) * 1e9

    def go(dx_um, dy_um):
        m.specimen.stage.absolute_move(
            StagePosition(x=x0 + dx_um * 1e-6, y=y0 + dy_um * 1e-6))
        state["moved"] = True

    def focus_here(size, expo, first=None):
        """Return the verified lens value at this place, or None."""
        shots = []
        px_box = [None]

        def add(off):
            foc.defocus = start_lens + off * 1e-9
            a, px = grab(size, expo)
            px_box[0] = px
            shots.append((off, ring_profile(a, px)))

        if first is not None:
            px_box[0] = first[1]
            shots.append((0.0, ring_profile(first[0], first[1])))
        else:
            add(0.0)
        add(2000.0)
        add(-2000.0)
        px = px_box[0]
        d, s, s2 = fitter.plain(shots, px)
        e, q, q2 = fitter.static_free(shots, px)
        log.append([size, d, round(s, 2), round(s2, 2), e, round(q, 2), round(q2, 2)])
        if s >= 0.27 and s - s2 >= 0.05:
            guess = d
            if q >= 0.4 and q - q2 >= 0.08 and s < 0.6:
                guess = e
        elif q >= 0.35 and q - q2 >= 0.06:
            guess = e
        else:
            return None

        focus_off = -guess
        for _ in range(3):
            if left() < 4:
                return None
            begin = len(shots)
            mags, scores = [], []
            for sign in (1.0, -1.0):
                add(focus_off + sign * 1500.0)
                c = fitter.curve(shots[-1][1], px)
                cc = np.where(np.abs(GRID - 1500.0) <= 700, c, -9.0)
                i = int(np.argmax(cc))
                mags.append(float(GRID[i]))
                scores.append(float(cc[i]))
            err = 0.5 * (mags[0] - mags[1])
            even = abs(0.5 * (mags[0] + mags[1]) - 1500.0) < 100
            da, qa, qa2 = fitter.static_free(shots, px)
            log.append(["chk", mags, [round(v, 2) for v in scores], da, round(qa, 2)])
            if even and min(scores) > 0.5 and abs(err) >= 150:
                focus_off -= err
                continue
            sym = focus_off - err
            if even and min(scores) > 0.7 and abs(-da - sym) <= 40:
                return start_lens + sym * 1e-9

            # weak rings: one more pair, then independent subsets must agree
            if left() < 3:
                return None
            add(focus_off + 2500.0)
            add(focus_off - 2500.0)
            da, qa, qa2 = fitter.static_free(shots, px)
            db, qb, _ = fitter.static_free(shots[begin:], px)
            dc, qc, _ = fitter.static_free(shots[:begin], px)
            log.append(["weak", da, round(qa, 2), round(qa2, 2), db, dc])
            good = (qa >= 0.4 and qa - qa2 >= 0.08
                    and abs(db - da) <= 30 and abs(dc - da) <= 60)
            return start_lens - da * 1e-9 if good else None
        return None

    def try_place(check_empty):
        """Image the present place and focus on it if it holds material."""
        foc.defocus = start_lens
        if not check_empty:
            res = focus_here(512, 4.0)
            if res is None and left() > 18:
                res = focus_here(1024, 4.0)
            return res
        first = grab(512, state["expo"])
        mean = float(first[0].mean())
        if mean < 5000 and state["expo"] < 8:
            state["expo"] = float(min(8.0, state["expo"] * 40000.0 / max(mean, 1.0)))
            first = grab(512, state["expo"])
        elif first[0].max() >= 0.98 * CLIP_512:
            state["expo"] *= 0.1
            first = grab(512, state["expo"])
        if is_empty(first[0]):
            state["empty"] += 1
            return None
        res = focus_here(512, state["expo"], first)
        if res is None and left() > 20:
            res = focus_here(1024, min(10.0, 4.0 * state["expo"]))
        return res

    def walk_to_material():
        """Walk along +x at low magnification with a wide beam until
        material covers the centre. Returns the distance in um, or None."""
        mag = m.optics.magnification
        mag0 = mag.value
        int0 = float(m.optics.intensity)
        found = None
        try:
            vals = [v for v in mag.available_values
                    if "LM" not in str(v.objective_lens_mode).upper()]
            noms = np.array([float(v.nominal) for v in vals])
            mag.value = vals[int(np.argmin(np.abs(np.log(noms / 7300.0))))]
            m.optics.intensity = float(min(1.0, int0 + 0.15))
            foc.defocus = start_lens + 15e-6      # phase contrast at coarse pixels
            go(0.0, 0.0)
            expo = 0.2
            ref, _ = grab(512, expo)
            for _ in range(3):
                if ref.max() < 0.9 * CLIP_512:
                    break
                expo *= 0.3
                ref, _ = grab(512, expo)
            inside = lit_interior(ref)
            yy, xx = np.indices(ref.shape)
            r2 = (yy - ref.shape[0] / 2.0) ** 2 + (xx - ref.shape[1] / 2.0) ** 2
            centre = (r2 < 25 ** 2) & inside
            survey_log.append(["ref", round(float(ref.max())), int(inside.sum())])
            if centre.sum() < 500:
                return None
            sref = gaussian_filter(ref, 3)
            level = float(np.median(sref[centre]))
            noise = float(np.median(texture(ref)[centre]))
            dist = 0.0
            a = ref
            while True:
                s = gaussian_filter(a, 3)
                # the first picture is judged against its own empty centre
                rel = s / level if a is ref else s / np.maximum(sref, 1.0)
                limit = 0.03 if a is ref else 0.008
                tex = texture(a) / noise
                mat = ((np.abs(rel - 1.0) > limit) | (tex > 1.3)) & inside
                frac = float(mat.sum()) / float(inside.sum())
                cen = float(mat[centre].mean())
                survey_log.append([round(dist, 1), round(frac, 2), round(cen, 2),
                                   round(float(np.median(rel[centre])), 3),
                                   round(float(np.median(tex[centre])), 2)])
                if cen > 0.8:
                    found = dist
                    break
                if left() < 14 or dist > 45:
                    break
                dist += 1.5 if frac > 0.02 else 5.0
                go(dist, 0.0)
                a, _ = grab(512, expo)
        finally:
            m.optics.intensity = int0
            mag.value = mag0
            foc.defocus = start_lens
        return found

    places = [(0.0, 0.0)]
    for radius, count in ((0.4, 4), (0.9, 6)):
        for j in range(count):
            ang = 2 * np.pi * j / count
            places.append((radius * np.cos(ang), radius * np.sin(ang)))

    result = None
    error = None
    try:
        for dx, dy in places:
            if left() < 8:
                break
            if dx != 0.0 or dy != 0.0:
                go(dx, dy)
            result = try_place(True)
            if result is not None:
                break
        if result is None and left() > 16:
            dist = walk_to_material()
            if dist is not None:
                for ox, oy in ((0.0, 0.0), (0.5, 0.0), (0.0, 0.8), (0.0, -0.8),
                               (1.5, 0.0), (3.0, 0.0)):
                    if left() < 8:
                        break
                    if ox != 0.0 or oy != 0.0:
                        go(dist + ox, oy)
                    result = try_place(False)
                    if result is not None:
                        break
    except Exception as exc:
        error = repr(exc)[:300]
        result = None

    if result is not None:
        foc.defocus = result
    else:
        foc.defocus = start_lens
        if state["moved"]:
            try:
                m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
            except Exception as exc:
                error = (error or "") + " restore: " + repr(exc)[:200]

    out = {"verified": result is not None,
           "lens_change_nm": round((float(foc.defocus) - start_lens) * 1e9, 1),
           "images": state["images"], "empty_views": state["empty"],
           "stage_moved": state["moved"], "time_s": round(time.time() - t0, 2)}
    if error:
        out["error"] = error
    out["survey"] = survey_log
    out["log"] = log
    return out
```