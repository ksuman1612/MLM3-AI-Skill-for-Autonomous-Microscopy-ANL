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

# Your latest version (v01)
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
MIN_WIDE_R2 = 0.6       # three pure-noise spectra reach about 0.45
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
    best, best_value = current, -np.inf
    for mat in [current] + axis_maps():
        s = mat @ move_px
        r = (int(round(s[1])) + span) % h
        c = (int(round(s[0])) + span) % w
        value = float(cc[np.ix_(r, c)].max())
        if value > best_value * (1.0 + 1e-9) or not np.isfinite(best_value):
            best, best_value = mat, value
    return best


def nominal_of(value):
    return float(getattr(value, "nominal", value))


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
                # The centre is known to be empty, so look away from it.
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

# Evidence
Not run, the rule checker refused it:
line 206: getattr is not allowed

# Best version so far (v00), better than the latest
```python
import math
import time

import numpy as np
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {
    "name": "tem_autofocus",
    "task": "tem_autofocus",
    "instrument": "TEM",
    "description": "Focus the objective lens by a joint Thon-ring fit to a "
                   "short defocus series, checked with independent images.",
    "parameters": {},
}

SIZE = 1024
EXPOSURE_S = 1.0
SEARCH_NM = 7000.0      # focus is searched this far either side of the start
TIME_BUDGET_S = 42.0    # no new round is started after this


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


def run(microscope, **params) -> dict:
    t0 = time.time()
    m = microscope
    tem = m.optics.focusing.tem
    start = float(tem.defocus)
    lam = wavelength_nm(float(m.optics.acceleration_voltage.value))

    k2 = None
    records = []
    history = []
    estimate = None
    verified = False
    images = 0
    moves = 0
    round_s = 0.0

    wide = [0.0, -900.0, 1300.0]
    brackets = [
        [-800.0, 600.0, 0.0],
        [900.0, -500.0, 250.0],
        [-1100.0, 750.0, -300.0],
    ]
    bracket_no = 0

    while True:
        elapsed = time.time() - t0
        if history and elapsed + round_s > TIME_BUDGET_S:
            break
        t_round = time.time()

        first = estimate is None
        if first:
            settings = list(wide)
        else:
            steps = brackets[bracket_no % len(brackets)]
            settings = [estimate + s for s in steps]
            bracket_no += 1

        new = []
        for rel in settings:
            tem.defocus = start + rel * 1e-9
            time.sleep(0.1)
            r = m.acquisition.acquire_camera_image(
                CameraType.BM_CETA, SIZE, EXPOSURE_S)
            pixel_nm = float(r.metadata.binary_result.pixel_size.x) * 1e9
            k2, p = power_spectrum(r.data, pixel_nm)
            new.append((rel, p))
            images += 1
        records.extend(new)

        if first:
            joint = fit_focus(records, k2, lam)
            history.append({"stage": "wide", "joint": joint})
            no_signal = joint["r2"] < 0.35 or joint["edge"]
            if no_signal and moves < 1:
                # Probably an empty hole or solid metal: try a nearby area.
                pos = m.specimen.stage.position
                m.specimen.stage.absolute_move(
                    StagePosition(x=float(pos.x) + 4.0e-7,
                                  y=float(pos.y) + 2.5e-7))
                moves += 1
                records = []
                round_s = time.time() - t_round
                if time.time() - t0 + round_s > TIME_BUDGET_S:
                    estimate = joint["z"]
                    break
                continue
            estimate = joint["z"]
        else:
            alone = fit_focus(new, k2, lam)
            everything = fit_focus(records, k2, lam)
            # Refit without strongly defocused images, whose rings are damped
            # by the limited coherence of the source.
            near = [r for r in records
                    if abs(r[0] - everything["z"]) < 2500.0]
            if len(near) >= 4:
                joint = fit_focus(near, k2, lam)
            else:
                joint = everything
            history.append({"stage": "bracket", "joint": joint,
                            "independent": alone})
            previous = estimate
            estimate = joint["z"]
            verified = bool(
                abs(joint["z"] - alone["z"]) < 40.0
                and abs(joint["z"] - previous) < 150.0
                and joint["r2"] > 0.5
                and joint["margin"] > 1.1
                and alone["margin"] > 1.1
                and not joint["edge"]
            )
            if verified:
                break
        round_s = time.time() - t_round

    if estimate is None:
        estimate = 0.0
    final = start + estimate * 1e-9
    tem.defocus = final

    return {
        "verified": bool(verified),
        "start_lens_defocus_m": start,
        "final_lens_defocus_m": final,
        "estimated_start_defocus_m": -estimate * 1e-9,
        "images": images,
        "stage_moves": moves,
        "fits": history,
        "elapsed_s": time.time() - t0,
    }

```
All official seeds pass (score 0.966). ## Stress cases: other specimens, and views that start on a hole
pass rate 0.22, mean time 33.2 s, score 0.200
seed 1 on hole: FAIL, 38.9 s, 24 images, check {"defocus_nm": 4538.114289283865}
seed 2 on hole: FAIL, 41.7 s, 30 images, check {"defocus_nm": 2665.807386414405}
seed 3 on hole: FAIL, 37.6 s, 27 images, check {"defocus_nm": 3209.505222912548}
seed 1 on MgO_cubes_on_lacey: pass, 11.5 s, 6 images, check {"defocus_nm": -9.626082704956627}
seed 2 on MgO_cubes_on_lacey: pass, 10.2 s, 6 images, check {"defocus_nm": -9.58810950206449}
seed 3 on MgO_cubes_on_lacey: FAIL, 38.6 s, 21 images, check {"defocus_nm": 7769.187947815396}
seed 1 on SrTiO3_ion_milled: FAIL, 40.8 s, 27 images, check {"defocus_nm": 2864.473239708833}
seed 2 on SrTiO3_ion_milled: FAIL, 41.4 s, 30 images, check {"defocus_nm": -5149.528634232241}
seed 3 on SrTiO3_ion_milled: FAIL, 38.2 s, 27 images, check {"defocus_nm": 6975.209115781603}

--- seed 1 on hole (FAIL): start {'defocus_nm': 1038.0381930317687}
returned: {"verified": false, "start_lens_defocus_m": 2.795420302284863e-07, "final_lens_defocus_m": 3.7795420302284865e-06, "estimated_start_defocus_m": -3.5000000000000004e-06, "images": 24, "stage_moves": 0, "fits": [{"stage": "wide", "joint": {"z": 1336.0, "phi": 0.0, "r2": 0.3853209639484563, "margin": 1.0237792988764332, "edge": false}}, {"stage": "bracket", "joint": {"z": 1348.0, "phi": 0.09999999999999998, "r2": 0.1909393226297248, "margin": 1.0129020339216015, "edge": false}, "independent": {"z": 4470.0, "phi": -0.47500000000000003, "r2": 0.37573678262169263, "margin": 1.02682957104512, "edge": false}}, {"stage": "bracket", "joint": {"z": -316.0, "phi": -0.6, "r2": 0.11513370507458764, "margi
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 1038.054, "size": 1024, "lens_nm": 280, "stage_xy_um": [4.03, -2.61], "mean": 14515.0, "contrast": 0.0193}
  {"defocus_nm": 138.083, "size": 1024, "lens_nm": -620, "stage_xy_um": [4.03, -2.61], "mean": 14293.5, "contrast": 0.0194}
  {"defocus_nm": 2344.073, "size": 1024, "lens_nm": 1580, "stage_xy_um": [4.03, -2.61], "mean": 14849.6, "contrast": 0.019}
  {"defocus_nm": 1574.07, "size": 1024, "lens_nm": 816, "stage_xy_um": [4.03, -2.61], "mean": 14652.5, "contrast": 0.0192}
  {"defocus_nm": 2980.059, "size": 1024, "lens_nm": 2216, "stage_xy_um": [4.03, -2.61], "mean": 15017.4, "contrast": 0.0189}
  {"defocus_nm": 2374.06, "size": 1024, "lens_nm": 1616, "stage_xy_um": [4.03, -2.61], "mean": 14859.4, "contrast": 0.0191}
  {"defocus_nm": 3292.058, "size": 1024, "lens_nm": 2528, "stage_xy_um": [4.03, -2.61], "mean": 15103.7, "contrast": 0.0189}
  {"defocus_nm": 1886.059, "size": 1024, "lens_nm": 1128, "stage_xy_um": [4.03, -2.61], "mean": 14735.0, "contrast": 0.0191}
  {"defocus_nm": 2642.067, "size": 1024, "lens_nm": 1878, "stage_xy_um": [4.03, -2.61], "mean": 14931.7, "contrast": 0.019}
  {"defocus_nm": -377.917, "size": 1024, "lens_nm": -1136, "stage_xy_

Find the cause of the failures in the evidence, then write the repaired complete file.