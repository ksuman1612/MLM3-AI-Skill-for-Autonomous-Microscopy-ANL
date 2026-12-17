# Task
name: tem_autofocus
goal: Bring the objective lens to focus (true defocus zero) in TEM imaging. The start defocus is 0.5 to 3 um, either
  sign, at 200 kx on gold particles on holey carbon.
success: abs(true defocus) < 50 nm
parameters: {}
time_limit_s: 60


## Microscope calls (AutoScript; `m` is the microscope passed to run)

from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point

- image: r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exposure_s); r.data (2D array, counts with shot
  noise); r.metadata.binary_result.pixel_size.x (m). size 512, 1024, 2048 or 4096. About 1 s at 512, 2 to 4 s at 1024.
- focus: m.optics.focusing.tem.defocus (m, read and write). The reading is the lens setting, not the true defocus:
  the two differ by an unknown offset of several um that depends on the specimen height, so only changes of it carry meaning.
- stage: m.specimen.stage.position (.x .y .z in m, .a .b in rad); m.specimen.stage.absolute_move(StagePosition(x=, y=, z=, a=))
  with any subset of axes. Alpha tilt is limited to +-70 degrees.
- magnification: v = list(m.optics.magnification.available_values); m.optics.magnification.value = v[i]; v[i].nominal is the
  number. The field of view is about 3.0 um at 20 kx, 1.2 um at 50 kx, 0.6 um at 98 kx and 0.31 um at 190 kx.
- high tension: m.optics.acceleration_voltage.value (V).
- illumination: m.optics.intensity (C2 lens, 0 to 1); m.optics.deflectors.beam_shift = Point(x, y) (m);
  m.optics.stigmators.condenser_stigmator = Point(x, y); m.optics.aperture_mechanisms.C2.position = Point(x, y).

# Score
success rate / (1 + mean run time / 300 s), on seeds you have not seen.

# Your latest version (v04)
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
                   "are recognised and left by a low magnification survey "
                   "with a spread beam.",
    "parameters": {},
}

SIZE = 1024
EXPOSURE_S = 1.0
SEARCH_NM = 7000.0      # focus is searched this far either side of the start
TIME_BUDGET_S = 48.0    # no round may be expected to end after this
RELOCATE_LIMIT_S = 30.0  # no survey is started after this
STALL_S = 10.0          # a first image slower than this is a one-off stall
NORMAL_IMAGE_S = 3.0    # what such an image is charged to the budget
MIN_STRUCTURE = 1.5     # low-k power over the white noise level
MIN_SPOTS = 1.5         # raw over outlier-free ring power; noise gives 1
MIN_WIDE_R2 = 0.5       # three pure-noise spectra reach about 0.45
SURVEY_NOMINALS = (20000.0, 6000.0, 2500.0)
FULLY_LIT = 0.93        # lit fraction at which the beam covers the survey
MIN_CONTRAST = 0.002    # rms contrast below this is not called structure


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
    r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, 0.5)
    image = np.array(r.data, dtype=float)
    px = float(r.metadata.binary_result.pixel_size.x)
    lit = lit_mask(image)
    diameter = 2.0 * math.sqrt(float(lit.sum()) / math.pi) * px
    return {"image": image, "px": px, "fraction": float(lit.mean()),
            "diameter": diameter}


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


def relocate(m, fov_m, axis_map, calib, deadline):
    """Bring a thin, structured area to the centre of the view.

    Returns (axis map, number of stage moves, number of images, arrived).
    The magnification and the illumination are always restored.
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

    moves = 0
    images = 0
    arrived = False
    if not choices:
        pos = m.specimen.stage.position
        m.specimen.stage.absolute_move(StagePosition(
            x=float(pos.x) + 1.0e-6, y=float(pos.y) + 0.6e-6))
        time.sleep(0.3)
        return axis_map, 1, 0, False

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

            pos = m.specimen.stage.position
            if target is not None:
                # The feature must shift by -target: solve map @ move = -target.
                move_px = axis_map.T @ (-np.array(target))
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
                    v = np.array([float(pos.x), float(pos.y)])
                    r = float(np.hypot(v[0], v[1]))
                    outward = v / r if r > 0.3e-6 else np.array([1.0, 0.0])
                span = min(min(image.shape) * px,
                           max(shot["diameter"], fov_m))
                move = outward * min(0.8 * span * 1.6 ** blind_no,
                                     max(10.0e-6, 0.8 * span))
                blind_no += 1
                last = None
            m.specimen.stage.absolute_move(StagePosition(
                x=float(pos.x) + float(move[0]),
                y=float(pos.y) + float(move[1])))
            moves += 1
            time.sleep(0.3)
    finally:
        m.optics.intensity = intensity
        mag.value = original
        time.sleep(0.2)
    return axis_map, moves, images, arrived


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
    axis_map = np.array([[-1.0, 0.0], [0.0, -1.0]])
    calib = {}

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
        blank = False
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
            axis_map, n_moves, n_images, arrived = relocate(
                m, fov_m, axis_map, calib,
                t0 + stall + RELOCATE_LIMIT_S + 4.0)
            moves += n_moves
            images += n_images
            history.append({"stage": "survey", "moves": n_moves,
                            "images": n_images, "arrived": bool(arrived)})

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

# Evidence
All official seeds pass (score 0.963). ## Stress cases: other specimens, and views that start on a hole
pass rate 0.67, mean time 31.2 s, score 0.604
seed 1 on hole: pass, 36.0 s, 21 images, check {"defocus_nm": -7.915441944372624}
seed 2 on hole: pass, 39.0 s, 23 images, check {"defocus_nm": -0.15682815953191143}
seed 3 on hole: pass, 28.1 s, 21 images, check {"defocus_nm": -6.681222426594723}
seed 1 on MgO_cubes_on_lacey: pass, 12.1 s, 6 images, check {"defocus_nm": -5.618802862501654}
seed 2 on MgO_cubes_on_lacey: pass, 12.2 s, 6 images, check {"defocus_nm": -11.541539789877168}
seed 3 on MgO_cubes_on_lacey: pass, 12.4 s, 6 images, check {"defocus_nm": -2.773395526914303}
seed 1 on SrTiO3_ion_milled: FAIL, 41.1 s, 7 images, check {"defocus_nm": 854.3476022189277}
seed 2 on SrTiO3_ion_milled: FAIL, 44.6 s, 6 images, check {"defocus_nm": -2535.6392397858635}
seed 3 on SrTiO3_ion_milled: FAIL, 55.4 s, 5 images, check {"defocus_nm": 2509.2805783616805}

--- seed 1 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': 854.4025795226237}
returned: {"verified": false, "start_lens_defocus_m": 9.567817767607896e-08, "final_lens_defocus_m": 9.567817767607896e-08, "estimated_start_defocus_m": null, "images": 7, "stage_moves": 2, "fits": [{"stage": "blank", "structure": 1.07764704140086, "spots": 1.006820915414573}, {"stage": "survey", "moves": 2, "images": 5, "arrived": false}, {"stage": "blank", "structure": 1.0642123333977689, "spots": 1.0178140033799459}], "stall_s": 0.0, "elapsed_s": 41.109946966171265}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 854.402, "size": 1024, "lens_nm": 96, "stage_xy_um": [0.03, 1.79], "mean": 14444.3, "contrast": 0.0193}
  {"defocus_nm": 854.4, "size": 512, "lens_nm": 96, "stage_xy_um": [0.03, 1.79], "mean": 224424.1, "contrast": 2.8278}
  {"defocus_nm": 854.395, "size": 512, "lens_nm": 96, "stage_xy_um": [0.03, 1.79], "mean": 290531.9, "contrast": 2.0058}
  {"defocus_nm": 854.403, "size": 512, "lens_nm": 96, "stage_xy_um": [0.03, 1.79], "mean": 6626.4, "contrast": 0.0294}
  {"defocus_nm": 854.348, "size": 512, "lens_nm": 96, "stage_xy_um": [0.03, 1.79], "mean": 48200.6, "contrast": 0.0178}
  {"defocus_nm": 854.354, "size": 512, "lens_nm": 96, "stage_xy_um": [3.25, -1.84], "mean": 48176.9, "contrast": 0.0109}
  {"defocus_nm": 854.343, "size": 1024, "lens_nm": 96, "stage_xy_um": [8.9, -5.04], "mean": 14435.6, "contrast": 0.0193}

--- seed 2 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': -2535.572200594473}
returned: {"verified": false, "start_lens_defocus_m": -5.1531265100108815e-06, "final_lens_defocus_m": -5.1531265100108815e-06, "estimated_start_defocus_m": null, "images": 6, "stage_moves": 1, "fits": [{"stage": "blank", "structure": 1.0700750343858438, "spots": 1.0116924085814325}, {"stage": "survey", "moves": 1, "images": 4, "arrived": false}, {"stage": "blank", "structure": 1.08004367464962, "spots": 1.0118006451622015}], "stall_s": 0.0, "elapsed_s": 44.60485005378723}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": -2535.566, "size": 1024, "lens_nm": -5153, "stage_xy_um": [-0.94, -0.82], "mean": 13626.2, "contrast": 0.0199}
  {"defocus_nm": -2535.564, "size": 512, "lens_nm": -5153, "stage_xy_um": [-0.94, -0.82], "mean": 237119.6, "contrast": 2.7411}
  {"defocus_nm": -2535.576, "size": 512, "lens_nm": -5153, "stage_xy_um": [-0.94, -0.82], "mean": 290246.5, "contrast": 2.0607}
  {"defocus_nm": -2535.568, "size": 512, "lens_nm": -5153, "stage_xy_um": [-0.94, -0.82], "mean": 6638.2, "contrast": 0.0294}
  {"defocus_nm": -2535.627, "size": 512, "lens_nm": -5153, "stage_xy_um": [-0.94, -0.82], "mean": 48303.0, "contrast": 0.0377}
  {"defocus_nm": -2535.639, "size": 1024, "lens_nm": -5153, "stage_xy_um": [-0.84, -4.35], "mean": 13614.9, "contrast": 0.0199}

--- seed 3 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': 2509.186597849317}
returned: {"verified": false, "start_lens_defocus_m": 4.2584147065132e-06, "final_lens_defocus_m": 4.2584147065132e-06, "estimated_start_defocus_m": null, "images": 5, "stage_moves": 1, "fits": [{"stage": "blank", "structure": 1.0782108389905598, "spots": 1.0162767606704945}, {"stage": "survey", "moves": 1, "images": 4, "arrived": false}], "stall_s": 0.0, "elapsed_s": 55.43268299102783}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 2509.2, "size": 1024, "lens_nm": 4258, "stage_xy_um": [-1.64, -1.06], "mean": 14838.5, "contrast": 0.019}
  {"defocus_nm": 2509.208, "size": 512, "lens_nm": 4258, "stage_xy_um": [-1.64, -1.06], "mean": 218335.7, "contrast": 2.8719}
  {"defocus_nm": 2509.21, "size": 512, "lens_nm": 4258, "stage_xy_um": [-1.64, -1.06], "mean": 289972.2, "contrast": 1.9797}
  {"defocus_nm": 2509.225, "size": 512, "lens_nm": 4258, "stage_xy_um": [-1.64, -1.06], "mean": 6603.7, "contrast": 0.0294}
  {"defocus_nm": 2509.277, "size": 512, "lens_nm": 4258, "stage_xy_um": [-1.64, -1.06], "mean": 47889.7, "contrast": 0.065}

--- seed 1 on hole (pass): start {'defocus_nm': 1038.0491309899262}
returned: {"verified": true, "start_lens_defocus_m": 2.794818934078655e-07, "final_lens_defocus_m": -7.665181065921345e-07, "estimated_start_defocus_m": 1.046e-06, "images": 21, "stage_moves": 11, "fits": [{"stage": "blank", "structure": 1.060030471595795, "spots": 1.0068544496753178}, {"stage": "survey", "moves": 11, "images": 14, "arrived": false}, {"stage": "wide", "joint": {"z": -1042.0, "phi": 0.024999999999999994, "r2": 0.9950104675554715, "margin": 70.56544837686579, "edge": false}}, {"stage": "bracket", "joint": {"z": -1046.0, "phi": 0.0, "r2": 0.9946876189415765, "margin": 100.60722352076917, "edge": false}, "independent": {"z": -1046.0, "phi": 0.0, "r2": 0.9982861204204002, "margin": 254.949
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 1038.06, "size": 1024, "lens_nm": 279, "stage_xy_um": [4.03, -2.61], "mean": 14511.9, "contrast": 0.0193}
  {"defocus_nm": 1038.08, "size": 512, "lens_nm": 279, "stage_xy_um": [4.03, -2.61], "mean": 223758.4, "contrast": 2.8326}
  {"defocus_nm": 1038.064, "size": 512, "lens_nm": 279, "stage_xy_um": [4.03, -2.61], "mean": 290995.2, "contrast": 2.0028}
  {"defocus_nm": 1038.059, "size": 512, "lens_nm": 279, "stage_xy_um": [4.03, -2.61], "mean": 6629.4, "contrast": 0.0294}
  {"defocus_nm": 1038.071, "size": 512, "lens_nm": 279, "stage_xy_um": [4.03, -2.61], "mean": 48205.6, "contrast": 0.0109}
  {"defocus_nm": 1038.07, "size": 512, "lens_nm": 279, "stage_xy_um": [9.47, -6.14], "mean": 48172.0, "contrast": 0.0109}
  {"defocus_nm": 1038.086, "size": 512, "lens_nm": 279, "stage_xy_um": [17.86, -11.58], "mean": 48173.1, "contrast": 0.0109}
  {"defocus_nm": 1038.067, "size": 512, "lens_nm": 279, "stage_xy_um": [26.25, -17.02], "mean": 48184.4, "contrast": 0.0109}
  {"defocus_nm": 1038.083, "size": 512, "lens_nm": 279, "stage_xy_um": [34.64, -22.46], "mean": 48193.9, "contrast": 0.0109}
  {"defocus_nm": 1038.083, "size": 512, "lens_nm": 279, "stage_xy_um": [43.04, -27.9], "mean": 48195.3, "contrast": 0.0109}
  {"defocus_nm": 1038.064, "size": 512, "lens_nm": 279, "stage_xy_um": [51.43, -33.34], "mean": 23959.2, "contrast": 0.9627}
  {"defocus_nm": 1038.084, "size": 512, "lens_nm": 279, "stage_xy_um": [51.43, -33.53], "mean": 23957.2, "contrast": 0.9628}
  {"defocus_nm": 1038.099, "size": 512, "lens_nm": 279, "stage_xy_um": [51.23, -33.54], "mean": 28241.7, "contrast": 0.808}
  {"defocus_nm": 1038.096, "size": 512, "lens_nm": 279, "stage_xy_um": [51.23, -33.18], "mean": 28248.3, "contrast": 0.808}
  {"defocus_nm": 1038.106, "size": 512, "lens_nm": 279, "stage_xy_um": [51.6, -33.18], "mean": 23887.2, "contrast": 0.9672}
  {"defocus_nm": 1038.093, "size": 1024, "lens_nm": 279, "stage_xy_um": [51.66, -33.4], "mean": 14486.1, "contrast": 0.0963}
  {"defocus_nm": 138.079, "size": 1024, "lens_nm": -621, "stage_xy_um": [51.66, -33.4], "mean": 7129.7, "contrast": 0.2951}
  {"defocus_nm": 2344.097, "size": 1024, "lens_nm": 1579, "stage_xy_um": [51.66, -33.4], "mean": 7417.1, "contrast": 0.3}
  {"defocus_nm": -803.923, "size": 1024, "lens_nm": -1563, "stage_xy_um": [51.66, -33.4], "mean": 7030.8, "contrast": 0.2988}
  {"defocus_nm": 602.074, "size": 1024, "lens_nm": -163, "stage_xy_um": [51.66, -33.4], "mean": 7195.1, "contrast": 0.2988}
  {"defocus_nm": -3.921, "size": 1024, "lens_nm": -763, "stage_xy_um": [51.66, -33.4], "mean": 7116.8, "contrast": 0.284}

# Best version so far (v02), better than the latest
```python
import math
import time

import numpy as np
from scipy.ndimage import gaussian_filter, minimum_filter
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {
    "name": "tem_autofocus",
    "task": "tem_autofocus",
    "instrument": "TEM",
    "description": "Focus the objective lens by a joint Thon-ring fit to a "
                   "short defocus series, checked with independent images. "
                   "Empty views are recognised and left by a low "
                   "magnification survey.",
    "parameters": {},
}

SIZE = 1024
EXPOSURE_S = 1.0
SEARCH_NM = 7000.0      # focus is searched this far either side of the start
TIME_BUDGET_S = 48.0    # no round may be expected to end after this
RELOCATE_LIMIT_S = 30.0  # no survey is started after this
MIN_STRUCTURE = 1.5     # low-k power over the white noise level
MIN_WIDE_R2 = 0.5       # three pure-noise spectra reach about 0.45
SURVEY_NOMINALS = (20000.0, 6000.0)


def wavelength_nm(volts):
    """Relativistic electron wavelength in nm."""
    return 1.226426 / math.sqrt(volts * (1.0 + 0.978476e-6 * volts))


def power_spectrum(image, pixel_nm):
    """Rotationally averaged power in bins that are uniform in k^2 (nm^-2)."""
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
    count = np.maximum(np.bincount(idx, minlength=nb), 1)
    power = np.bincount(idx, weights=p[ok], minlength=nb) / count
    centre = np.bincount(idx, weights=k2[ok], minlength=nb) / count
    return centre, power


def structure_ratio(power):
    """Low-frequency power relative to the high-frequency (noise) level.

    Shot noise is white, so an empty view gives about 1 at any defocus.
    """
    n = len(power)
    low = float(np.mean(power[:max(n // 5, 2)]))
    high = float(np.mean(power[-max(n // 7, 2):]))
    return low / max(high, 1e-30)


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


# ---------------------------------------------------------------- survey

def texture_map(image, patch):
    """Relative structure power around each pixel, and where it is usable.

    patch is the width, in survey pixels, of the field of view that is used
    for focusing.
    """
    a = np.asarray(image, dtype=float)
    d = gaussian_filter(a, 1.0) - gaussian_filter(a, patch / 2.0)
    local = np.maximum(gaussian_filter(a, patch / 3.0), 1e-6)
    power = gaussian_filter(d * d, patch / 4.0)

    # White noise level from a mixed second difference (variance 4 sigma^2).
    lap = a[:-1, :-1] - a[:-1, 1:] - a[1:, :-1] + a[1:, 1:]
    sigma2 = (float(np.median(np.abs(lap))) / 0.6745) ** 2 / 4.0
    floor = 0.08 * sigma2   # what a Gaussian of 1 pixel leaves of it

    score = np.maximum(power - floor, 0.0) / local ** 2
    ref = float(np.percentile(local, 90))
    width = max(int(2 * patch), 3)
    ok = power > 2.5 * floor
    ok &= local > 0.5 * ref                              # thin enough
    ok &= minimum_filter(local, size=width) > 0.2 * ref  # not the beam edge
    border = int(math.ceil(patch / 2.0))
    inside = np.zeros(a.shape, dtype=bool)
    inside[border:-border, border:-border] = True
    return score, ok & inside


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
    """Axis map that best explains the shift between two survey images."""
    def prepare(img):
        a = np.asarray(img, dtype=float)
        a = a / max(float(a.mean()), 1e-6)
        return gaussian_filter(a, 2.0) - gaussian_filter(a, 25.0)

    fa = np.fft.fft2(prepare(before))
    fb = np.fft.fft2(prepare(after))
    cc = np.real(np.fft.ifft2(fb * np.conj(fa)))
    h, w = cc.shape
    span = np.arange(-8, 9)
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


def relocate(m, fov_m, axis_map, deadline):
    """Bring a thin, structured area to the centre of the view.

    Returns (axis map, number of stage moves, number of images, arrived).
    The magnification is always restored.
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

    moves = 0
    images = 0
    arrived = False
    if not choices:
        pos = m.specimen.stage.position
        m.specimen.stage.absolute_move(StagePosition(
            x=float(pos.x) + 1.0e-6, y=float(pos.y) + 0.6e-6))
        time.sleep(0.3)
        return axis_map, 1, 0, False

    blind = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (-1.0, 0.0)]
    blind_no = 0
    level = 0
    last = None          # (image, move in pixels) of a targeted move
    try:
        mag.value = choices[level]
        time.sleep(0.2)
        for _ in range(7):
            if time.time() > deadline:
                break
            r = m.acquisition.acquire_camera_image(
                CameraType.BM_CETA, 512, 0.5)
            images += 1
            image = np.array(r.data, dtype=float)
            px = float(r.metadata.binary_result.pixel_size.x)
            patch = min(max(fov_m / px, 6.0), min(image.shape) / 4.0)
            score, ok = texture_map(image, patch)

            if last is not None:
                near = nearest_target(score, ok, 0.25, 0.0)
                if near is not None and math.hypot(*near) < 0.25 * patch:
                    arrived = True
                    break
                axis_map = identify_map(last[0], image, last[1], axis_map)
                target = nearest_target(score, ok, 0.5, 0.0)
            else:
                # The centre is known to be unusable, so look away from it.
                target = nearest_target(score, ok, 0.5, 0.5 * patch)

            pos = m.specimen.stage.position
            if target is not None:
                # The feature must shift by -target: solve map @ move = -target.
                move_px = axis_map.T @ (-np.array(target))
                move = move_px * px
                last = (image, move_px)
            elif level + 1 < len(choices):
                level += 1
                mag.value = choices[level]
                time.sleep(0.2)
                last = None
                continue
            else:
                step = 0.8 * min(image.shape) * px
                direction = blind[blind_no % len(blind)]
                blind_no += 1
                move = np.array(direction) * step
                last = None
            m.specimen.stage.absolute_move(StagePosition(
                x=float(pos.x) + float(move[0]),
                y=float(pos.y) + float(move[1])))
            moves += 1
            time.sleep(0.3)
    finally:
        mag.value = original
        time.sleep(0.2)
    return axis_map, moves, images, arrived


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
    axis_map = np.array([[-1.0, 0.0], [0.0, -1.0]])

    wide = [0.0, -900.0, 1300.0]
    brackets = [
        [-800.0, 600.0, 0.0],
        [900.0, -500.0, 250.0],
        [-1100.0, 750.0, -300.0],
    ]
    bracket_no = 0

    while time.time() - t0 + round_s <= TIME_BUDGET_S:
        t_round = time.time()
        first = estimate is None
        if first:
            settings = list(wide)
            records = []
        else:
            steps = brackets[bracket_no % len(brackets)]
            settings = [estimate + s for s in steps]
            bracket_no += 1

        new = []
        blank = False
        for rel in settings:
            tem.defocus = start + rel * 1e-9
            time.sleep(0.1)
            r = m.acquisition.acquire_camera_image(
                CameraType.BM_CETA, SIZE, EXPOSURE_S)
            images += 1
            pixel_m = float(r.metadata.binary_result.pixel_size.x)
            fov_m = pixel_m * min(r.data.shape[0], r.data.shape[1])
            k2, p = power_spectrum(r.data, pixel_m * 1e9)
            if first and not new:
                ratio = structure_ratio(p)
                if ratio < MIN_STRUCTURE:
                    history.append({"stage": "blank", "structure": ratio})
                    blank = True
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
            round_s = max(time.time() - t_round, 3.0)

        if blank:
            records = []
            bracket_no = 0
            if time.time() - t0 > RELOCATE_LIMIT_S:
                break
            tem.defocus = start
            axis_map, n_moves, n_images, arrived = relocate(
                m, fov_m, axis_map, t0 + RELOCATE_LIMIT_S + 4.0)
            moves += n_moves
            images += n_images
            history.append({"stage": "survey", "moves": n_moves,
                            "arrived": bool(arrived)})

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
        "elapsed_s": time.time() - t0,
    }

```
All official seeds pass (score 0.967). ## Stress cases: other specimens, and views that start on a hole
pass rate 0.67, mean time 28.5 s, score 0.609
seed 1 on hole: pass, 30.3 s, 22 images, check {"defocus_nm": 0.14433770703784551}
seed 2 on hole: pass, 19.3 s, 14 images, check {"defocus_nm": -0.45201960361429805}
seed 3 on hole: pass, 31.9 s, 22 images, check {"defocus_nm": -2.275908175494713}
seed 1 on MgO_cubes_on_lacey: pass, 13.5 s, 6 images, check {"defocus_nm": -3.614872859138294}
seed 2 on MgO_cubes_on_lacey: pass, 35.0 s, 14 images, check {"defocus_nm": -9.569803492257721}
seed 3 on MgO_cubes_on_lacey: pass, 25.7 s, 14 images, check {"defocus_nm": 7.155418377644338}
seed 1 on SrTiO3_ion_milled: FAIL, 32.4 s, 33 images, check {"defocus_nm": 860.3676403922598}
seed 2 on SrTiO3_ion_milled: FAIL, 36.2 s, 40 images, check {"defocus_nm": -2535.5524447330713}
seed 3 on SrTiO3_ion_milled: FAIL, 32.7 s, 33 images, check {"defocus_nm": 2509.1375890647696}

--- seed 1 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': 860.3957181801717}
returned: {"verified": false, "start_lens_defocus_m": 1.0183804416874883e-07, "final_lens_defocus_m": 1.0183804416874883e-07, "estimated_start_defocus_m": null, "images": 33, "stage_moves": 28, "fits": [{"stage": "blank", "structure": 1.0642065849630824}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.0936876408921508}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.079023535335865}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.0681310140507028}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.0933900366233653}], "elapsed_s": 32.35472512245178}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 860.392, "size": 1024, "lens_nm": 102, "stage_xy_um": [0.04, 1.79], "mean": 14483.3, "contrast": 0.0193}
  {"defocus_nm": 860.382, "size": 512, "lens_nm": 102, "stage_xy_um": [0.04, 1.79], "mean": 224417.7, "contrast": 2.8279}
  {"defocus_nm": 860.383, "size": 512, "lens_nm": 102, "stage_xy_um": [0.05, 1.65], "mean": 224420.9, "contrast": 2.8279}
  {"defocus_nm": 860.379, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.08, 1.66], "mean": 224416.3, "contrast": 2.8279}
  {"defocus_nm": 860.392, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.1, 1.53], "mean": 224417.5, "contrast": 2.8279}
  {"defocus_nm": 860.383, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.24, 1.51], "mean": 224420.1, "contrast": 2.8279}
  {"defocus_nm": 860.395, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.26, 1.38], "mean": 224418.3, "contrast": 2.8279}
  {"defocus_nm": 860.412, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.4, 1.38], "mean": 224418.9, "contrast": 2.8279}
  {"defocus_nm": 860.403, "size": 1024, "lens_nm": 102, "stage_xy_um": [-0.39, 1.25], "mean": 14479.6, "contrast": 0.0193}
  {"defocus_nm": 860.4, "size": 512, "lens_nm": 102, "stage_xy_um": [-

Find the cause of the failures in the evidence, then write the repaired complete file.