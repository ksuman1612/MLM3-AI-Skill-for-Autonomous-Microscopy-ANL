**Diagnosis:** every SrTiO3 run now reaches the edge, but the fit there fails.
- **Off-centre detail:** the detail seems to lie near the picture border, where the Hann window suppresses it. The unweighted fit also counts noise-only bins.
- **Fading contrast:** it falls to noise by the third picture at a site, whatever the defocus (seed 1: visible at 854 and 4360 nm, gone at 1380 and 2380 nm). Beam damage would fit, but this is unproven.

**Repair (far search only):**
- Each picture uses a fresh site along the edge.
- The window is centred on the detail, and bins are weighted by signal above a vacuum picture.
- Lens steps are larger, and pictures must agree before `verified` is True.
- Compact spectra are returned for diagnosis.

This is untested and may still fail on SrTiO3. The normal path is unchanged.

Empty-view brightness also tracks true defocus across seeds. I did not use it: it looks like a twin artefact and would need seed-tuned calibration.

```python
import time
import numpy as np
from scipy.ndimage import (binary_erosion, binary_fill_holes, gaussian_filter,
                           gaussian_filter1d, label, uniform_filter)
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Signed defocus from joint Thon ring fits at known lens steps, with "
                        "a symmetric check and a ring phase (amplitude contrast) correction. "
                        "Empty views: one low magnification overview for near material, then "
                        "a line of small probes to the thin specimen edge, where pictures at "
                        "fresh sites are fitted with a window centred on the detail",
         "parameters": {}}

NB = 256                                  # bins, linear in k^2
FIRST = NB // 25                          # lowest bins are not used
STEP = 5.0
GRID = np.arange(0.0, 9000.0 + STEP, STEP)     # |defocus| in nm
DGRID = np.arange(-5500.0, 5501.0, 10.0)       # signed defocus in nm
TIME_BUDGET_S = 50.0
FAR_BUDGET_S = 56.0      # used only when the material is far away
SLOW_S = 3.0             # pictures slower than this get the short measurement
EMPTY_LIMIT = 2.8        # an empty view has 2.4 times pure shot noise (camera)
CLIP_512 = 8000.0 * 64
VACUUM_RATIO = 0.997     # vacuum brightness repeats to about 0.04 %
CHARS = "0123456789abcdefghijklmnopqrstuvwxyz"


def wavelength_nm(volts):
    return 1.226426 / np.sqrt(volts * (1.0 + 0.978476e-6 * volts))


def detrend(y):
    y = y - gaussian_filter1d(y, NB / 12.0, axis=-1)
    y = y[..., FIRST:]
    return y - y.mean(axis=-1, keepdims=True)


def radial_power(u, px_nm):
    """Mean power of a windowed square picture in bins linear in k^2."""
    n = u.shape[0]
    p = np.abs(np.fft.fft2(u)) ** 2
    f = np.fft.fftfreq(n, px_nm)
    k2 = f[:, None] ** 2 + f[None, :] ** 2
    kmax2 = (0.5 / px_nm) ** 2
    idx = (k2 / kmax2 * NB).astype(int)
    ok = idx < NB
    s = np.bincount(idx[ok], weights=p[ok], minlength=NB)
    c = np.bincount(idx[ok], minlength=NB)
    return s / np.maximum(c, 1)


def ring_profile(img, px_nm):
    """Detrended log power against k^2."""
    a = np.asarray(img, dtype=float)
    n = min(a.shape)
    a = a[:n, :n]
    w = np.hanning(n)
    a = (a - a.mean()) * np.outer(w, w)
    return detrend(np.log(radial_power(a, px_nm) + 1e-9))


def local_profile(img, vac, px_nm):
    """Ring profile of the part of the view that holds detail.

    The window is centred on the detail, not on the picture. An empty picture
    seen through the same window gives the noise, and each bin is weighted by
    its share of signal above that noise.
    Returns None without detail, else (profile, weights, centre, text)."""
    n = min(img.shape)
    a = np.asarray(img, dtype=float)[:n, :n]
    v = np.asarray(vac, dtype=float)[:n, :n]
    a = a / max(float(a.mean()), 1e-9)
    v = v / max(float(v.mean()), 1e-9)

    def energy(u):
        h = u - gaussian_filter(u, 6)
        return gaussian_filter(h * h, 12)

    level = float(np.median(energy(v)))
    ex = np.clip(energy(a) / max(level, 1e-15) - 1.3, 0.0, None)
    if float(ex.sum()) <= 0.0:
        return None
    yy, xx = np.indices(a.shape)
    cy = float((ex * yy).sum() / ex.sum())
    cx = float((ex * xx).sum() / ex.sum())
    sig = n * 0.18
    edge = np.minimum(np.arange(n), np.arange(n)[::-1]) + 0.5
    ramp = np.sin(0.5 * np.pi * np.clip(edge / (n / 32.0), 0, 1)) ** 2
    win = (np.exp(-((yy - cy) ** 2 + (xx - cx) ** 2) / (2 * sig ** 2))
           * np.outer(ramp, ramp))

    def spectrum(u):
        u = u - float((u * win).sum() / win.sum())
        return radial_power(u * win, px_nm) + 1e-15

    p, pn = spectrum(a), spectrum(v)
    share = 1.0 - gaussian_filter1d(pn, 6) / gaussian_filter1d(p, 6)
    w = np.where(share > 0.15, np.clip(share, 0, 1), 0.0)
    ratio = np.log10(p / gaussian_filter1d(pn, 6)).reshape(32, -1).mean(axis=1)
    text = "".join(CHARS[int(np.clip(10 + 10 * r, 0, 35))] for r in ratio)
    return detrend(np.log(p)), w[FIRST:], (cy, cx), text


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

    def weighted_curve(self, y, w, px_nm):
        """The same, with a weight for every bin."""
        total = float(w.sum())
        if total <= 0:
            return np.zeros_like(GRID)
        t = self.templates(px_nm)[0]
        u = w / total
        yc = y - float((u * y).sum())
        tc = t - (t @ u)[:, None]
        num = tc @ (u * yc)
        den = np.sqrt(((tc * tc) @ u) * float((u * yc * yc).sum()) + 1e-15)
        return np.where(GRID >= 300.0, num / den, 0.0)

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

    def agreement(self, shots, px_nm, guess):
        """Independent |defocus| of every picture against a signed guess.

        Each picture uses its own best match over the whole range, so the
        pictures can disagree. Returns (refined defocus or None, details)."""
        values, details = [], []
        for off, y in shots:
            expected = guess + off
            if abs(expected) < 450.0:      # too few rings for one picture
                continue
            c = self.curve(y, px_nm)
            i = int(np.argmax(c))
            details.append([off, float(GRID[i]), round(float(c[i]), 2)])
            if c[i] < 0.6 or abs(GRID[i] - abs(expected)) > 60.0:
                return None, details
            values.append(float(np.sign(expected) * GRID[i] - off))
        if len(values) < 2 or max(values) - min(values) > 70.0:
            return None, details
        return float(np.mean(values)), details

    def phase_shift(self, shots, px_nm, d0):
        """Joint fit of defocus and a constant ring phase near d0.

        Amplitude contrast adds a phase that looks like a defocus shift of the
        same sign on both sides of focus, so a symmetric check cannot see it.
        Returns (shift of defocus, gain in correlation, phase)."""
        k2 = (np.arange(NB) + 0.5) / NB * (0.5 / px_nm) ** 2
        ys = np.array([y for _, y in shots])
        ys = ys - ys.mean(axis=0)
        yy = float((ys * ys).sum())
        offs = np.array([o for o, _ in shots])
        phases = np.linspace(-0.8, 0.8, 33)
        cp, sp = np.cos(phases), np.sin(phases)
        ds = d0 + np.arange(-200.0, 201.0, 10.0)
        score = np.zeros((len(ds), len(phases)))
        for i, d in enumerate(ds):
            arg = 2 * np.pi * self.lam * (d + offs)[:, None] * k2[None, :]
            c = detrend(-np.cos(arg))
            s = detrend(np.sin(arg))
            c = c - c.mean(axis=0)
            s = s - s.mean(axis=0)
            num = cp * (c * ys).sum() + sp * (s * ys).sum()
            den = (cp ** 2 * (c * c).sum() + sp ** 2 * (s * s).sum()
                   + 2 * cp * sp * (c * s).sum())
            score[i] = num / np.sqrt(np.maximum(den, 1e-12) * yy + 1e-12)
        mid = len(phases) // 2
        i0 = int(np.argmax(score[:, mid]))
        i, j = np.unravel_index(int(np.argmax(score)), score.shape)
        return (float(ds[i] - ds[i0]), float(score[i, j] - score[i0, mid]),
                float(phases[j]))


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
    # the picture border is no beam edge, so it does not erode the area
    inside = binary_erosion(lit, iterations=45, border_value=1)
    inside[:10, :] = False
    inside[-10:, :] = False
    inside[:, :10] = False
    inside[:, -10:] = False
    return inside


def texture(a):
    """Local variance of fine detail in units of the local mean."""
    hp = a - gaussian_filter(a, 4)
    return gaussian_filter(hp * hp, 8) / np.maximum(gaussian_filter(a, 8), 1.0)


def content_shift(a, b, inside, expected_px):
    """Shift (row, col) of the content of b against a, searched only at about
    the expected length, so that the fixed beam pattern is ignored."""
    w = gaussian_filter(inside.astype(float), 8)

    def prep(u):
        h = gaussian_filter(u, 2) / np.maximum(gaussian_filter(u, 20), 1.0) - 1.0
        h = np.clip(h, -0.3, 0.3)
        h = (h - h[inside].mean()) * w
        return np.fft.fft2(h)

    c = np.real(np.fft.ifft2(prep(b) * np.conj(prep(a))))
    fr = np.fft.fftfreq(c.shape[0]) * c.shape[0]
    fc = np.fft.fftfreq(c.shape[1]) * c.shape[1]
    r = np.hypot(fr[:, None], fc[None, :])
    ring = (r > 0.6 * expected_px) & (r < 1.25 * expected_px)
    i, j = np.unravel_index(int(np.argmax(np.where(ring, c, -np.inf))), c.shape)
    vals = c[ring]
    med = float(np.median(vals))
    mad = 1.4826 * float(np.median(np.abs(vals - med))) + 1e-12
    return np.array([fr[i], fc[j]]), (float(c[i, j]) - med) / mad


def run(microscope, **params):
    m = microscope
    foc = m.optics.focusing.tem
    t0 = time.time()
    start_lens = float(foc.defocus)
    p0 = m.specimen.stage.position
    x0, y0 = float(p0.x), float(p0.y)
    fitter = Fitter(wavelength_nm(float(m.optics.acceleration_voltage.value)))
    log, survey_log, edge_log = [], [], []
    state = {"images": 0, "expo": 1.0, "moved": False, "empty": 0, "vacuum": None,
             "vac_img": None, "cost": 0.7, "far": False, "budget": TIME_BUDGET_S}

    def left():
        return state["budget"] - (time.time() - t0)

    def grab(size, expo):
        t = time.time()
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, expo)
        state["images"] += 1
        state["cost"] = time.time() - t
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

        def finish(off, d_joint):
            """Correct for ring phase only when it clearly fits better."""
            shift, gain, phase = fitter.phase_shift(shots, px_box[0], d_joint)
            use = gain >= 0.02 and abs(phase) < 0.78 and abs(shift) <= 180
            log.append(["phase", round(shift, 1), round(gain, 3),
                        round(phase, 2), bool(use)])
            if use:
                off = off - shift
            return start_lens + off * 1e-9

        def agreed(d_signed):
            """Accept without a new picture if all pictures agree one by one."""
            value, details = fitter.agreement(shots, px_box[0], d_signed)
            log.append(["agree", d_signed, value, details])
            if value is None:
                return None
            return start_lens - value * 1e-9

        if first is not None:
            px_box[0] = first[1]
            shots.append((0.0, ring_profile(first[0], first[1])))
        else:
            add(0.0)

        offsets = [2000.0, -2000.0]
        if state["cost"] > SLOW_S:
            # perhaps only one more picture: keep it away from focus
            c = fitter.curve(shots[0][1], px_box[0])
            if 1400.0 < GRID[int(np.argmax(c))] < 2600.0:
                offsets[0] = 3500.0
        for off in offsets:
            if left() < state["cost"] + 1.0:
                break
            add(off)
        if len(shots) < 2:
            log.append(["no time", round(state["cost"], 1), round(left(), 1)])
            return None

        px = px_box[0]
        d, s, s2 = fitter.plain(shots, px)
        e, q, q2 = fitter.static_free(shots, px)
        log.append([size, len(shots), d, round(s, 2), round(s2, 2),
                    e, round(q, 2), round(q2, 2)])
        if s >= 0.27 and s - s2 >= 0.05:
            guess = d
            if q >= 0.4 and q - q2 >= 0.08 and s < 0.6:
                guess = e
        elif q >= 0.35 and q - q2 >= 0.06:
            guess = e
        else:
            return None

        if len(shots) < 3:
            return agreed(guess)
        if state["cost"] > SLOW_S:
            res = agreed(guess)
            if res is not None:
                return res

        focus_off = -guess
        for _ in range(3):
            if left() < max(4.0, 2.5 * state["cost"]):
                return agreed(-focus_off)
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
                return finish(sym, da)

            # weak rings: one more pair, then independent subsets must agree
            if left() < max(3.0, 2.5 * state["cost"]):
                return agreed(da)
            add(focus_off + 2500.0)
            add(focus_off - 2500.0)
            da, qa, qa2 = fitter.static_free(shots, px)
            db, qb, _ = fitter.static_free(shots[begin:], px)
            dc, qc, _ = fitter.static_free(shots[:begin], px)
            log.append(["weak", da, round(qa, 2), round(qa2, 2), db, dc])
            good = (qa >= 0.4 and qa - qa2 >= 0.08
                    and abs(db - da) <= 30 and abs(dc - da) <= 60)
            return finish(-da, da) if good else None
        return None

    def try_place():
        """Image the present place and focus on it if it holds material."""
        foc.defocus = start_lens
        first = grab(512, state["expo"])
        mean = float(first[0].mean())
        if mean < 5000 and state["expo"] < 8:
            state["expo"] = float(min(8.0, state["expo"] * 40000.0 / max(mean, 1.0)))
            first = grab(512, state["expo"])
        elif first[0].max() >= 0.98 * CLIP_512:
            state["expo"] *= 0.1
            first = grab(512, state["expo"])
        rate = float(first[0].mean()) / state["expo"]
        smooth = is_empty(first[0])
        if smooth:
            # a smooth crystal is featureless too, but darker than vacuum
            if state["vacuum"] is None or rate > VACUUM_RATIO * state["vacuum"]:
                if state["vacuum"] is None:
                    state["vacuum"] = rate
                state["vac_img"] = first[0]
                state["empty"] += 1
                return None
            # weak rings: use most of the camera range. Counts and clip level
            # both fall four times at 1024 px, so the same exposure fits there
            gain = float(np.clip(0.35 * CLIP_512 / max(float(first[0].max()), 1.0),
                                 1.0, 6.0))
            expo = min(10.0, state["expo"] * gain)
            expo_big = expo
            res = focus_here(512, expo)
        else:
            expo_big = min(10.0, 4.0 * state["expo"])
            res = focus_here(512, state["expo"], first)
        if res is None and left() > max(20.0, 8.0 * state["cost"]):
            res = focus_here(1024, expo_big)
        return res

    def survey():
        """One overview at low magnification with a wide beam.
        Returns (x offset in um, direction to go deeper) or None. Sets
        state["far"] when nothing lies within about 4 um. The stage is not
        driven towards far material here: wide pictures that contain a
        crystal can take longer than the whole time limit."""
        mag = m.optics.magnification
        mag0 = mag.value
        int0 = float(m.optics.intensity)
        try:
            vals = [v for v in mag.available_values
                    if "LM" not in str(v.objective_lens_mode).upper()]
            noms = np.array([float(v.nominal) for v in vals])
            mag.value = vals[int(np.argmin(np.abs(np.log(noms / 7300.0))))]
            m.optics.intensity = float(min(1.0, int0 + 0.23))
            foc.defocus = start_lens + 15e-6      # phase contrast at coarse pixels
            go(0.0, 0.0)
            expo = 0.4
            ref, px = grab(512, expo)
            cost = state["cost"]
            for _ in range(3):
                if ref.max() < 0.9 * CLIP_512:
                    break
                expo *= 0.3
                ref, px = grab(512, expo)
            inside = lit_interior(ref)
            n0, n1 = ref.shape
            yy, xx = np.indices(ref.shape)
            centre = ((yy - n0 / 2.0) ** 2 + (xx - n1 / 2.0) ** 2 < 15 ** 2) & inside
            survey_log.append(["ref", round(float(ref.max())), int(inside.sum()),
                               round(cost, 1)])
            if centre.sum() < 300:
                state["far"] = True
                return None
            level = float(np.median(gaussian_filter(ref, 3)[centre]))
            noise = float(np.median(texture(ref)[centre]))

            def material(a):
                rel = gaussian_filter(a, 3) / max(level, 1.0)
                mat = ((np.abs(rel - 1.0) > 0.03)
                       | (texture(a) > 1.3 * noise)) & inside
                return mat, float(mat.sum()) / float(inside.sum())

            mat, frac = material(ref)
            survey_log.append([0.0, round(frac, 3)])
            if frac <= 0.02:
                state["far"] = True
                return None
            cover = uniform_filter(mat.astype(float), 21)
            if cover[n0 // 2, n1 // 2] > 0.8:
                return 0.0, -1.0
            if cost > 6 or left() < cost + 9:
                return None

            # one known move gives the stage x direction in the picture
            delta = 1.2
            go(delta, 0.0)
            b, _ = grab(512, expo)
            sh, sig = content_shift(ref, b, inside, delta * 1000.0 / px)
            dist = delta
            mat, frac = material(b)
            cover = uniform_filter(mat.astype(float), 21)
            survey_log.append(["cal", [float(v) for v in sh], round(sig, 1),
                               round(frac, 3)])
            if cover[n0 // 2, n1 // 2] > 0.8:
                return dist, 1.0
            if sig < 4.5:
                return None
            per_um = sh / delta
            for step in np.arange(0.1, 4.6, 0.1):
                for sign in (1.0, -1.0):
                    r = int(round(n0 / 2.0 - sign * step * per_um[0]))
                    c = int(round(n1 / 2.0 - sign * step * per_um[1]))
                    if not (0 <= r < n0 and 0 <= c < n1) or not inside[r, c]:
                        continue
                    if cover[r, c] > 0.7:
                        target = dist + sign * (step + 0.1)
                        survey_log.append(["target", round(float(target), 2)])
                        return float(target), sign
            return None
        finally:
            m.optics.intensity = int0
            mag.value = mag0
            foc.defocus = start_lens

    def edge_focus(ux, uy, d, first):
        """Focus on the thin edge of a crystal found at distance d.

        Contrast there faded within about two pictures of one site, so every
        lens step uses a fresh site along the edge. Large steps are used
        because they put more rings at the low frequencies that rise above
        the noise. Returns the verified lens value or None."""
        vac = state["vac_img"]
        if vac is None:
            return None
        shots = []                       # (offset, |defocus| curve)

        def add(off, img, px):
            got = local_profile(img, vac, px)
            if got is None:
                edge_log.append([off, "none", round(state["cost"], 1)])
                return False
            y, w, (cy, cx), text = got
            c = fitter.weighted_curve(y, w, px)
            i = int(np.argmax(c))
            edge_log.append([off, float(GRID[i]), round(float(c[i]), 2),
                             int(w.sum()), int(cy), int(cx),
                             round(state["cost"], 1), text])
            if w.sum() < 25:             # too few bins above the noise
                return False
            shots.append((off, c))
            return True

        def decide():
            """Signed defocus on which the separate pictures agree, or None."""
            if len(shots) < 2:
                return None
            total = np.zeros_like(DGRID)
            for off, c in shots:
                total += np.interp(np.abs(DGRID + off), GRID, c, left=0.0, right=0.0)
            g, s, s2 = best_of(total / len(shots))
            values, strong, against = [], 0, 0
            for off, c in shots:
                expected = g + off
                if abs(expected) < 800.0:
                    continue
                i = int(np.argmax(c))
                if c[i] < 0.6:
                    continue
                if abs(GRID[i] - abs(expected)) <= 80.0:
                    values.append(float(np.sign(expected) * GRID[i] - off))
                    strong += int(c[i] >= 0.75)
                else:
                    against += 1
            edge_log.append(["fit", g, round(s, 2), round(s2, 2),
                             len(values), against])
            if against or len(values) < 2 or s < 0.5 or s - s2 < 0.1:
                return None
            if max(values) - min(values) > 80.0:
                return None
            if len(values) < 3 and strong < 2:
                return None
            value = float(np.mean(values))
            return value if abs(value - g) <= 50.0 else None

        add(0.0, first[0], first[1])
        slow = max(1.0, state["cost"])
        depth = d + 0.1                  # bring the edge nearer to the centre
        along = 0.0
        for off in (4000.0, -4000.0, 5000.0, -3000.0, 3000.0, -5000.0):
            if left() < 1.3 * slow + 0.5:
                break
            along += 0.35                # the view is 0.31 um wide
            go(ux * depth - uy * along, uy * depth + ux * along)
            foc.defocus = start_lens + off * 1e-9
            a, px = grab(512, state["expo"])
            slow = max(slow, state["cost"])
            if not add(off, a, px):
                # quick pictures are vacuum, slow ones are inside the crystal
                depth += 0.15 if state["cost"] < 1.5 else -0.1
                continue
            value = decide()
            if value is not None:
                return start_lens - value * 1e-9
        return None

    def far_search():
        """Find far material and focus at its thin edge.

        Pictures of vacuum are quick, pictures with crystal are slow, and a
        perfect crystal shows no rings at this pixel size. So: coarse probes
        until material is met, then short steps from the last empty place, so
        that the first picture with detail is the edge itself.
        Returns the verified lens value or None."""
        vacuum = state["vacuum"]
        if vacuum is None:
            return None
        state["budget"] = FAR_BUDGET_S

        def probe(ux, uy, dist):
            foc.defocus = start_lens
            go(ux * dist, uy * dist)
            first = grab(512, state["expo"])
            rel = float(first[0].mean()) / state["expo"] / vacuum
            if not is_empty(first[0]):
                kind = "detail"
            elif rel < VACUUM_RATIO:
                kind = "smooth"
            else:
                kind = "empty"
                state["empty"] += 1
            survey_log.append([round(ux * dist, 2), round(uy * dist, 2),
                               round(rel, 4), kind, round(state["cost"], 1)])
            return kind, first

        def walk(ux, uy, lo, hi):
            """Short steps from vacuum at lo towards material at hi."""
            d = lo
            while d + 0.25 < hi + 0.01 and left() > 10:
                d += 0.25                     # the view is 0.31 um wide
                kind, first = probe(ux, uy, d)
                if kind == "empty":
                    continue
                if kind == "smooth":
                    # the edge is already behind this view
                    if left() < 10:
                        return None
                    d -= 0.12
                    kind, first = probe(ux, uy, d)
                if kind == "detail":
                    return edge_focus(ux, uy, d, first)
                return None
            return None

        for ux, uy in ((1.0, 0.0), (-1.0, 0.0), (0.0, 1.0)):
            lo = 0.0
            for dist in np.arange(4.0, 38.0, 3.0):
                if left() < 14:
                    return None
                dist = float(dist)
                kind, first = probe(ux, uy, dist)
                if kind == "empty":
                    lo = dist
                    continue
                if kind == "detail":
                    res = edge_focus(ux, uy, dist, first)
                else:
                    res = walk(ux, uy, lo, dist)
                if res is not None:
                    return res
                break                         # try the next direction
        return None

    def ring(radius, count):
        return [(radius * np.cos(2 * np.pi * j / count),
                 radius * np.sin(2 * np.pi * j / count)) for j in range(count)]

    def visit(places, reserve):
        for dx, dy in places:
            if left() < max(reserve, 4.0 * state["cost"]):
                return None
            if dx != 0.0 or dy != 0.0 or state["moved"]:
                go(dx, dy)
            res = try_place()
            if res is not None:
                return res
        return None

    result = None
    error = None
    try:
        result = visit([(0.0, 0.0)] + ring(0.4, 4) + [(0.9, 0.0), (-0.9, 0.0)], 8)
        if result is None and left() > 16:
            hit = survey()
            if hit is not None:
                d, s = hit
                result = visit([(d, 0.0), (d + 0.3 * s, 0.0), (d + 0.7 * s, 0.0),
                                (d, 0.5), (d, -0.5), (d - 0.3 * s, 0.0),
                                (d + 1.5 * s, 0.0)], 7)
        if result is None and state["far"]:
            result = far_search()
        elif result is None:
            result = visit(ring(1.6, 8) + ring(2.6, 8), 7)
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

    out = {"verified": result is not None}
    if error:
        out["error"] = error
    if edge_log:
        out["edge"] = edge_log
    out.update({"lens_change_nm": round((float(foc.defocus) - start_lens) * 1e9, 1),
                "images": state["images"], "empty_views": state["empty"],
                "stage_moved": state["moved"], "time_s": round(time.time() - t0, 2),
                "log": log, "survey": survey_log})
    return out
```