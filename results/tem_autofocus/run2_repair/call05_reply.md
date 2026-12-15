**Diagnosis (inferred from the evidence, not run):**
- **Empty start:** the SrTiO3 views start in vacuum. Comparing the three seeds, the specimen edge lies a few µm towards stage -x.
- **Wrong direction:** v04 saw the edge at the top of the survey image, but its assumed image-to-stage map sent the stage along -y or +x, into vacuum.
- **Lost time:** the wide survey image containing SrTiO3 seems to take about 25 to 45 s, leaving no time to correct.

**Repair:**
- An empty start now triggers four short probes at working magnification, 4.5 µm away along the stage axes. -x goes first because of this evidence; the other directions follow.
- If a probed area gives no usable fit, the skill bisects towards the vacuum side, where a wedge is thinner.
- The wide survey remains as fallback, with a corrected starting map, a small overshoot past edges, and no second image after a slow one.

**Risk:** hole starts may take a few seconds longer if all probes miss.

```python
import math
import time

import numpy as np
from scipy.ndimage import distance_transform_edt, gaussian_filter
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {
    "name": "tem_autofocus",
    "task": "tem_autofocus",
    "instrument": "TEM",
    "description": "Focus the objective lens by a joint Thon-ring fit to a "
                   "short defocus series, checked with independent images. "
                   "Bragg spots are rejected from the spectra. Empty views "
                   "are recognised and left by short probes at the working "
                   "magnification, then by a low magnification survey with "
                   "a spread beam.",
    "parameters": {},
}

SIZE = 1024
EXPOSURE_S = 1.0
SEARCH_NM = 7000.0      # focus is searched this far either side of the start
TIME_BUDGET_S = 54.0    # no round may be expected to end after this
RELOCATE_LIMIT_S = 32.0  # no search for material is started after this
STALL_S = 10.0          # a first image slower than this is a one-off stall
NORMAL_IMAGE_S = 3.0    # what such an image is charged to the budget
SLOW_SURVEY_S = 6.0     # a survey image slower than this is not repeated
MIN_STRUCTURE = 1.5     # low-k power over the white noise level
MIN_PROBE_STRUCTURE = 1.3  # the same for a probe, which has a smaller k range
MIN_SPOTS = 1.5         # raw over outlier-free ring power; noise gives 1
MIN_WIDE_R2 = 0.5       # three pure-noise spectra reach about 0.45
SURVEY_NOMINALS = (20000.0, 6000.0, 2500.0)
FULLY_LIT = 0.93        # lit fraction at which the beam covers the survey
MIN_CONTRAST = 0.002    # rms contrast below this is not called structure
PROBE_RADIUS_M = 4.5e-6  # distance of the probes from an empty start
PROBE_DIRECTIONS = ((-1.0, 0.0), (0.0, 1.0), (1.0, 0.0), (0.0, -1.0))
MAX_BISECTIONS = 2


def wavelength_nm(volts):
    """Relativistic electron wavelength in nm."""
    return 1.226426 / math.sqrt(volts * (1.0 + 0.978476e-6 * volts))


def power_spectrum(image, pixel_nm):
    """Ring-averaged power in bins that are uniform in k^2 (nm^-2).

    Returns (bin centres, power without outliers, plain mean power). Speckle
    and shot noise have exponentially distributed power, for which the mean
    is exp(Euler gamma) times the geometric mean. Pixels far above that are
    Bragg spots or edge streaks, which do not follow the Thon rings.
    """
    a = np.asarray(image, dtype=float)
    n = min(a.shape[0], a.shape[1])
    a = a[:n, :n]
    mean = float(a.mean())
    if mean <= 0:
        mean = 1.0
    a = a / mean - 1.0
    w = np.hanning(n)
    f = np.fft.rfft2(a * w[:, None] * w[None, :])
    p = f.real ** 2 + f.imag ** 2
    ky = np.fft.fftfreq(n, pixel_nm)
    kx = np.fft.rfftfreq(n, pixel_nm)
    k2 = ky[:, None] ** 2 + kx[None, :] ** 2

    kmax = min(0.9 * 0.5 / pixel_nm, 1.4)
    lo, hi, step = 0.02, kmax ** 2, 0.01
    nb = max(int((hi - lo) / step), 10)
    step = (hi - lo) / nb
    idx = np.floor((k2 - lo) / step).astype(int)
    ok = (idx >= 0) & (idx < nb)
    idx = idx[ok]
    values = p[ok]
    count = np.maximum(np.bincount(idx, minlength=nb), 1)
    raw = np.bincount(idx, weights=values, minlength=nb) / count
    centre = np.bincount(idx, weights=k2[ok], minlength=nb) / count

    logs = np.log(values + 1e-30)
    typical = 1.781 * np.exp(
        np.bincount(idx, weights=logs, minlength=nb) / count)
    keep = values <= 10.0 * typical[idx]
    kept = np.maximum(np.bincount(idx[keep], minlength=nb), 1)
    power = np.bincount(idx[keep], weights=values[keep], minlength=nb) / kept
    return centre, power, raw


def structure_ratio(power):
    """Low-frequency power relative to the high-frequency (noise) level.

    Shot noise is white, so an empty view gives about 1 at any defocus.
    """
    n = len(power)
    low = float(np.mean(power[:max(n // 5, 2)]))
    high = float(np.mean(power[-max(n // 7, 2):]))
    return low / max(high, 1e-30)


def spot_ratio(power, raw):
    """Largest excess of the plain ring mean over the outlier-free one."""
    return float(np.max(raw / np.maximum(power, 1e-30)))


def cost_map(lens, y, k2, lam, zgrid, phis):
    """Residual for each (phi, focus setting).

    y has shape (images, bins) with zero mean over the images. In each bin an
    offset and a non-negative CTF amplitude are solved in closed form.
    """
    tss = np.sum(y ** 2, axis=0)
    out = np.empty((len(phis), len(zgrid)))
    dz = lens[None, :] - zgrid[:, None]
    chi = math.pi * lam * dz[:, :, None] * k2[None, None, :]
    for i, phi in enumerate(phis):
        s = np.sin(chi + phi) ** 2
        s = s - s.mean(axis=1, keepdims=True)
        sy = np.sum(s * y[None, :, :], axis=1)
        ss = np.sum(s * s, axis=1) + 1e-6
        gain = np.where(sy > 0, sy ** 2 / ss, 0.0)
        out[i] = np.sum(tss[None, :] - gain, axis=1)
    return out, float(np.sum(tss))


def fit_focus(records, k2, lam):
    """Lens setting (nm, relative to the start) at which defocus is zero."""
    lens = np.array([r[0] for r in records], dtype=float)
    p = np.array([r[1] for r in records], dtype=float)
    y = p / np.maximum(p.mean(axis=0, keepdims=True), 1e-30) - 1.0

    zgrid = np.arange(-SEARCH_NM, SEARCH_NM + 1.0, 20.0)
    phis = np.linspace(-0.6, 0.6, 13)
    cost, tss = cost_map(lens, y, k2, lam, zgrid, phis)
    i, j = np.unravel_index(int(np.argmin(cost)), cost.shape)
    z0, phi0 = float(zgrid[j]), float(phis[i])

    zfine = z0 + np.arange(-60.0, 61.0, 2.0)
    pfine = np.clip(phi0 + np.linspace(-0.1, 0.1, 9), -0.6, 0.6)
    fine, tss = cost_map(lens, y, k2, lam, zfine, pfine)
    a, b = np.unravel_index(int(np.argmin(fine)), fine.shape)
    best = max(float(fine[a, b]), 1e-12)
    z = float(zfine[b])

    far = np.abs(zgrid - z) > 300.0
    rival = float(cost[:, far].min())
    return {
        "z": z,
        "phi": float(pfine[a]),
        "r2": 1.0 - best / max(tss, 1e-12),
        "margin": rival / best,
        "edge": abs(z) > SEARCH_NM - 100.0,
    }


# ---------------------------------------------------------------- probes

def stage_xy(m):
    """Stage position in the plane as an array (m)."""
    pos = m.specimen.stage.position
    return np.array([float(pos.x), float(pos.y)])


def move_xy(m, xy, settle):
    """Absolute stage move in the plane, followed by a settling time."""
    m.specimen.stage.absolute_move(
        StagePosition(x=float(xy[0]), y=float(xy[1])))
    time.sleep(settle)


def probe_ring(m, origin, deadline):
    """Look for material at four points around an empty position.

    The working magnification and illumination are kept, so each probe is a
    direct test of whether the view can be used for focusing.
    Returns (position or None, moves, images, list of structure ratios).
    """
    moves = 0
    images = 0
    ratios = []
    for direction in PROBE_DIRECTIONS:
        if time.time() > deadline:
            break
        target = origin + PROBE_RADIUS_M * np.array(direction)
        move_xy(m, target, 0.3)
        moves += 1
        r = m.acquisition.acquire_camera_image(
            CameraType.BM_CETA, 512, EXPOSURE_S)
        images += 1
        px_nm = float(r.metadata.binary_result.pixel_size.x) * 1e9
        centres, p, raw = power_spectrum(r.data, px_nm)
        ratio = structure_ratio(p)
        ratios.append(ratio)
        if ratio >= MIN_PROBE_STRUCTURE or spot_ratio(p, raw) >= MIN_SPOTS:
            return target, moves, images, ratios
    move_xy(m, origin, 0.3)
    moves += 1
    return None, moves, images, ratios


# ---------------------------------------------------------------- survey

def lit_mask(image):
    """Pixels reached by the beam."""
    s = gaussian_filter(np.asarray(image, dtype=float), 2.0)
    level = float(np.percentile(s, 99.5))
    if level <= 0:
        return np.zeros(s.shape, dtype=bool)
    return s > 0.25 * level


def texture_map(image, patch):
    """Structure score, usable pixels and relative residual image.

    patch is the width, in survey pixels, of the field of view that is used
    for focusing. All filters are normalised by the lit area, so the edge of
    the beam does not appear as structure.
    """
    a = np.asarray(image, dtype=float)
    empty = np.zeros(a.shape)
    nothing = np.zeros(a.shape, dtype=bool)
    lit = lit_mask(a)
    fraction = float(lit.mean())
    if fraction <= 0:
        return empty, nothing, empty
    if fraction >= FULLY_LIT:
        margin = 3.0
    else:
        radius = math.sqrt(float(lit.sum()) / math.pi)
        margin = max(5.0, 0.12 * radius)
    if lit.all():
        inner = lit
    else:
        inner = distance_transform_edt(lit) > margin
    if int(inner.sum()) < 200:
        return empty, nothing, empty
    w = inner.astype(float)

    def local_mean(values, sigma):
        return (gaussian_filter(values * w, sigma)
                / np.maximum(gaussian_filter(w, sigma), 1e-3))

    background = np.maximum(local_mean(a, patch / 2.0), 1e-6)
    d = (gaussian_filter(a, 1.0) - background) * w
    local = np.maximum(local_mean(a, patch / 3.0), 1e-6)
    power = local_mean(d * d, patch / 4.0)

    # White noise level from a mixed second difference (variance 4 sigma^2).
    lap = a[:-1, :-1] - a[:-1, 1:] - a[1:, :-1] + a[1:, 1:]
    lap = lap[inner[:-1, :-1]]
    if lap.size < 100:
        return empty, nothing, empty
    sigma2 = (float(np.median(np.abs(lap))) / 0.6745) ** 2 / 4.0
    floor = 0.08 * sigma2   # what a Gaussian of 1 pixel leaves of it

    score = np.maximum(power - floor, 0.0) / local ** 2
    ref = float(np.percentile(local[inner], 90))
    ok = inner & (power > 2.5 * floor)
    ok &= score > MIN_CONTRAST ** 2
    ok &= local > 0.5 * ref                              # thin enough
    border = int(math.ceil(patch / 2.0))
    inside = np.zeros(a.shape, dtype=bool)
    inside[border:-border, border:-border] = True
    return score, ok & inside, d / background


def nearest_target(score, ok, fraction, min_dist):
    """Closest good pixel to the centre as (dx, dy) in pixels, or None."""
    if not ok.any():
        return None
    rows, cols = np.indices(score.shape)
    dy = rows - (score.shape[0] - 1) / 2.0
    dx = cols - (score.shape[1] - 1) / 2.0
    dist = np.hypot(dx, dy)
    good = ok & (dist >= min_dist)
    if not good.any():
        return None
    good &= score >= fraction * float(score[good].max())
    dist = np.where(good, dist, np.inf)
    i, j = np.unravel_index(int(np.argmin(dist)), dist.shape)
    return float(dx[i, j]), float(dy[i, j])


def axis_maps():
    """The eight axis-aligned maps from a stage move to an image shift."""
    maps = []
    for sx in (-1.0, 1.0):
        for sy in (-1.0, 1.0):
            maps.append(np.array([[sx, 0.0], [0.0, sy]]))
            maps.append(np.array([[0.0, sx], [sy, 0.0]]))
    return maps


def identify_map(before, after, move_px, current):
    """Axis map that best explains the shift between two residual images."""
    fa = np.fft.fft2(gaussian_filter(before, 1.5))
    fb = np.fft.fft2(gaussian_filter(after, 1.5))
    cc = np.real(np.fft.ifft2(fb * np.conj(fa)))
    h, w = cc.shape
    # Narrow enough that the windows of different maps stay apart even for
    # a move of about ten pixels.
    reach = int(max(4.0, 0.08 * float(np.hypot(move_px[0], move_px[1]))))
    span = np.arange(-reach, reach + 1)
    best, best_value = current, None
    for mat in [current] + axis_maps():
        s = mat @ move_px
        r = (int(round(float(s[1]))) + span) % h
        c = (int(round(float(s[0]))) + span) % w
        value = float(cc[np.ix_(r, c)].max())
        if best_value is None or value > best_value:
            best, best_value = mat, value
    return best


def nominal_of(value):
    """Nominal magnification of a list entry, or of a plain number."""
    try:
        return float(value.nominal)
    except AttributeError:
        return float(value)


def survey_image(m):
    """One quick image with its pixel size, lit fraction and lit diameter."""
    t = time.time()
    r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, 0.5)
    seconds = time.time() - t
    image = np.array(r.data, dtype=float)
    px = float(r.metadata.binary_result.pixel_size.x)
    lit = lit_mask(image)
    diameter = 2.0 * math.sqrt(float(lit.sum()) / math.pi) * px
    return {"image": image, "px": px, "fraction": float(lit.mean()),
            "diameter": diameter, "seconds": seconds}


def spread_beam(m, calib, deadline):
    """Widen the beam until it covers the survey field.

    The beam diameter is close to linear in the C2 setting on one side of
    crossover, so two measured diameters give the setting that is needed.
    calib keeps the last usable slope. Returns (survey image, image count).
    """
    optics = m.optics
    first = float(optics.intensity)
    shot = survey_image(m)
    count = 1
    if shot["fraction"] >= FULLY_LIT:
        return shot, count
    want = 1.8 * min(shot["image"].shape) * shot["px"]
    points = [(first, shot["diameter"], shot)]
    slope = calib.get("slope")
    if slope:
        trial = first + (want - shot["diameter"]) / slope
    else:
        trial = first + 0.05 if first <= 0.9 else first - 0.05

    for _ in range(4):
        if time.time() > deadline:
            break
        largest = max(points, key=lambda q: q[1])
        trial = min(max(trial, largest[0] - 0.4), largest[0] + 0.4)
        trial = min(max(trial, 0.01), 0.99)
        if min(abs(trial - q[0]) for q in points) < 0.003:
            break
        optics.intensity = trial
        time.sleep(0.15)
        shot = survey_image(m)
        count += 1
        if shot["fraction"] >= FULLY_LIT:
            return shot, count
        points.append((trial, shot["diameter"], shot))
        top = sorted(points, key=lambda q: -q[1])[:2]
        slope = (top[0][1] - top[1][1]) / (top[0][0] - top[1][0])
        if abs(slope) < 1e-8:      # the beam does not respond
            break
        calib["slope"] = slope
        trial = top[0][0] + (want - top[0][1]) / slope

    largest = max(points, key=lambda q: q[1])
    optics.intensity = largest[0]
    time.sleep(0.15)
    return largest[2], count


def relocate(m, fov_m, axis_map, calib, deadline, widest_only):
    """Bring a thin, structured area to the centre of the view.

    Returns (axis map, number of stage moves, number of images, arrived,
    longest image time). The magnification and the illumination are always
    restored.
    """
    mag = m.optics.magnification
    values = list(mag.available_values)
    here = nominal_of(mag.value)
    original = min(values, key=lambda v: abs(nominal_of(v) - here))
    choices = []
    for want in SURVEY_NOMINALS:
        v = min(values, key=lambda q: abs(math.log(
            max(nominal_of(q), 1.0) / want)))
        if nominal_of(v) < 0.6 * here and all(
                nominal_of(v) != nominal_of(c) for c in choices):
            choices.append(v)
    if widest_only and len(choices) > 1:
        choices = choices[1:]

    moves = 0
    images = 0
    arrived = False
    longest = 0.0
    if not choices:
        move_xy(m, stage_xy(m) + np.array([1.0e-6, 0.6e-6]), 0.3)
        return axis_map, 1, 0, False, longest

    intensity = float(m.optics.intensity)
    blind_no = 0
    outward = None
    level = 0
    new_level = True
    last = None          # (residual image, move in pixels) of a targeted move
    try:
        mag.value = choices[level]
        time.sleep(0.2)
        for _ in range(12):
            if time.time() > deadline:
                break
            if new_level:
                shot, n = spread_beam(m, calib, deadline)
                images += n
                new_level = False
            else:
                shot = survey_image(m)
                images += 1
            longest = max(longest, shot["seconds"])
            image = shot["image"]
            px = shot["px"]
            patch = min(max(fov_m / px, 6.0), min(image.shape) / 4.0)
            score, ok, residual = texture_map(image, patch)

            if last is not None:
                near = nearest_target(score, ok, 0.25, 0.0)
                if near is not None and math.hypot(*near) < 0.25 * patch:
                    arrived = True
                    break
                axis_map = identify_map(last[0], residual, last[1], axis_map)
                target = nearest_target(score, ok, 0.5, 0.0)
            elif blind_no > 0:
                target = nearest_target(score, ok, 0.5, 0.0)
                if target is not None and (
                        math.hypot(*target) < 0.25 * patch):
                    arrived = True
                    break
            else:
                # The centre is known to be unusable, so look away from it.
                target = nearest_target(score, ok, 0.5, 0.5 * patch)

            pos = stage_xy(m)
            if target is not None:
                aim = np.array(target)
                dist = float(np.hypot(aim[0], aim[1]))
                if dist > patch:
                    # The nearest good pixel can lie on the empty side of an
                    # edge, because the score is smoothed. Go a little past.
                    aim = aim * (1.0 + 0.6 * patch / dist)
                # The feature must shift by -aim: solve map @ move = -aim.
                move_px = axis_map.T @ (-aim)
                move = move_px * px
                last = (residual, move_px)
            elif level + 1 < len(choices):
                level += 1
                mag.value = choices[level]
                time.sleep(0.2)
                new_level = True
                last = None
                continue
            else:
                # Nothing in the widest view: leave along one direction, away
                # from the stage centre, with growing steps.
                if outward is None:
                    r = float(np.hypot(pos[0], pos[1]))
                    outward = pos / r if r > 0.3e-6 else np.array([1.0, 0.0])
                span = min(min(image.shape) * px,
                           max(shot["diameter"], fov_m))
                move = outward * min(0.8 * span * 1.6 ** blind_no,
                                     max(10.0e-6, 0.8 * span))
                blind_no += 1
                last = None
            move_xy(m, pos + move, 0.3)
            moves += 1
            if target is not None and shot["seconds"] > SLOW_SURVEY_S:
                # Another such image is not affordable; the working view
                # decides whether the move was right.
                break
    finally:
        m.optics.intensity = intensity
        mag.value = original
        time.sleep(0.5)
    return axis_map, moves, images, arrived, longest


# ------------------------------------------------------------------- run

def run(microscope, **params) -> dict:
    t0 = time.time()
    m = microscope
    tem = m.optics.focusing.tem
    start = float(tem.defocus)
    lam = wavelength_nm(float(m.optics.acceleration_voltage.value))

    k2 = None
    fov_m = 3.0e-7
    records = []
    history = []
    estimate = None
    verified = False
    images = 0
    moves = 0
    round_s = 5.0
    stall = 0.0          # time lost in a stalled first image
    # Starting guess only: the top of the image is towards stage -x. It is
    # replaced by identify_map when two survey images show something else.
    axis_map = np.array([[0.0, 1.0], [-1.0, 0.0]])
    calib = {}
    probed = False
    outer = None         # empty position next to the probed material
    inner = None         # position at which a probe found material
    bisections = 0

    wide = [0.0, -900.0, 1300.0]
    brackets = [
        [-800.0, 600.0, 0.0],
        [900.0, -500.0, 250.0],
        [-1100.0, 750.0, -300.0],
    ]
    bracket_no = 0

    while time.time() - t0 - stall + round_s <= TIME_BUDGET_S:
        t_round = time.time()
        stall_before = stall
        first = estimate is None
        if first:
            settings = list(wide)
            records = []
        else:
            steps = brackets[bracket_no % len(brackets)]
            settings = [estimate + s for s in steps]
            bracket_no += 1

        new = []
        blank = False        # this view cannot be used
        empty = False        # and the reason is that nothing is in it
        for rel in settings:
            tem.defocus = start + rel * 1e-9
            time.sleep(0.1)
            r = m.acquisition.acquire_camera_image(
                CameraType.BM_CETA, SIZE, EXPOSURE_S)
            images += 1
            if images == 1:
                # Everything up to the first image is charged at its normal
                # cost, so that one stalled call does not end the run.
                waited = time.time() - t0
                if waited > STALL_S:
                    stall = waited - NORMAL_IMAGE_S
                    history.append({"stage": "stall", "seconds": waited})
            pixel_m = float(r.metadata.binary_result.pixel_size.x)
            fov_m = pixel_m * min(r.data.shape[0], r.data.shape[1])
            k2, p, raw = power_spectrum(r.data, pixel_m * 1e9)
            if first and not new:
                ratio = structure_ratio(p)
                spots = spot_ratio(p, raw)
                # Spots or streaks mean that there is material in the view,
                # so the series is taken and its fit decides.
                if ratio < MIN_STRUCTURE and spots < MIN_SPOTS:
                    history.append({"stage": "blank", "structure": ratio,
                                    "spots": spots})
                    blank = True
                    empty = True
                    break
            new.append((rel, p))

        if not blank:
            records.extend(new)
            if first:
                joint = fit_focus(records, k2, lam)
                history.append({"stage": "wide", "joint": joint})
                if joint["r2"] < MIN_WIDE_R2 or joint["edge"]:
                    blank = True
                else:
                    estimate = joint["z"]
            else:
                alone = fit_focus(new, k2, lam)
                everything = fit_focus(records, k2, lam)
                # Refit without strongly defocused images, whose rings are
                # damped by the limited coherence of the source.
                near = [q for q in records
                        if abs(q[0] - everything["z"]) < 2500.0]
                if len(near) >= 4:
                    joint = fit_focus(near, k2, lam)
                else:
                    joint = everything
                history.append({"stage": "bracket", "joint": joint,
                                "independent": alone})
                previous = estimate
                verified = bool(
                    abs(joint["z"] - alone["z"]) < 40.0
                    and abs(joint["z"] - previous) < 150.0
                    and joint["r2"] > 0.5
                    and joint["margin"] > 1.1
                    and alone["margin"] > 1.1
                    and not joint["edge"]
                )
                if verified:
                    estimate = joint["z"]
                    break
                if joint["r2"] < 0.5 or joint["edge"]:
                    # The estimate has no support: do not walk after noise.
                    estimate = None
                    blank = True
                else:
                    estimate = joint["z"]
            round_s = max(
                time.time() - t_round - (stall - stall_before), 3.0)

        if blank:
            records = []
            bracket_no = 0
            if time.time() - t0 - stall > RELOCATE_LIMIT_S:
                break
            tem.defocus = start
            deadline = t0 + stall + RELOCATE_LIMIT_S + 4.0
            here = stage_xy(m)

            if empty and not probed:
                probed = True
                t_probe = time.time()
                hit, n_moves, n_images, ratios = probe_ring(
                    m, here, deadline)
                moves += n_moves
                images += n_images
                history.append({"stage": "probe", "found": hit is not None,
                                "structure": ratios,
                                "seconds": time.time() - t_probe})
                if hit is not None:
                    outer = here
                    inner = hit
                    time.sleep(0.3)
                    continue
            elif inner is not None and bisections < MAX_BISECTIONS:
                # Between the empty point and the material lies the edge,
                # where a wedge is thinnest: halve the distance to it.
                bisections += 1
                if empty:
                    outer = here
                else:
                    inner = here
                move_xy(m, 0.5 * (outer + inner), 0.5)
                moves += 1
                history.append({"stage": "bisect", "was_empty": empty})
                continue

            inner = None
            axis_map, n_moves, n_images, arrived, longest = relocate(
                m, fov_m, axis_map, calib, deadline, probed)
            moves += n_moves
            images += n_images
            history.append({"stage": "survey", "moves": n_moves,
                            "images": n_images, "arrived": bool(arrived),
                            "longest_image_s": longest})

    # Without a supported estimate the start setting is the safest choice.
    shift = 0.0 if estimate is None else float(estimate)
    final = start + shift * 1e-9
    tem.defocus = final

    return {
        "verified": bool(verified),
        "start_lens_defocus_m": start,
        "final_lens_defocus_m": final,
        "estimated_start_defocus_m":
            None if estimate is None else -shift * 1e-9,
        "images": images,
        "stage_moves": moves,
        "fits": history,
        "stall_s": stall,
        "elapsed_s": time.time() - t0,
    }
```