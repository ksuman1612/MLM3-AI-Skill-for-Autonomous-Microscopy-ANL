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

# Your latest version (v02)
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

# Evidence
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
  {"defocus_nm": 860.4, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.39, 1.25], "mean": 224420.4, "contrast": 2.8279}
  {"defocus_nm": 860.381, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.39, 1.1], "mean": 224418.5, "contrast": 2.8279}
  {"defocus_nm": 860.389, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.53, 1.11], "mean": 224421.7, "contrast": 2.8279}
  {"defocus_nm": 860.394, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.55, 0.98], "mean": 224421.9, "contrast": 2.8279}
  {"defocus_nm": 860.387, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.68, 0.96], "mean": 224420.3, "contrast": 2.8279}
  {"defocus_nm": 860.391, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.68, 0.82], "mean": 224420.9, "contrast": 2.8279}
  {"defocus_nm": 860.373, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.8, 0.8], "mean": 224419.0, "contrast": 2.8279}
  {"defocus_nm": 860.367, "size": 1024, "lens_nm": 102, "stage_xy_um": [-0.82, 0.66], "mean": 14483.6, "contrast": 0.0193}
  {"defocus_nm": 860.365, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.82, 0.66], "mean": 224419.7, "contrast": 2.8279}
  {"defocus_nm": 860.364, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.82, 0.51], "mean": 224422.6, "contrast": 2.8279}
  {"defocus_nm": 860.367, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.95, 0.49], "mean": 224420.9, "contrast": 2.8278}
  {"defocus_nm": 860.372, "size": 512, "lens_nm": 102, "stage_xy_um": [-0.94, 0.35], "mean": 224421.1, "contrast": 2.8278}
  {"defocus_nm": 860.371, "size": 512, "lens_nm": 102, "stage_xy_um": [-1.07, 0.33], "mean": 224421.6, "contrast": 2.8278}
  {"defocus_nm": 860.373, "size": 512, "lens_nm": 102, "stage_xy_um": [-1.09, 0.19], "mean": 224421.8, "contrast": 2.8279}
  {"defocus_nm": 860.383, "size": 512, "lens_nm": 102, "stage_xy_um": [-1.22, 0.2], "mean": 224420.2, "contrast": 2.8278}
  {"defocus_nm": 860.395, "size": 1024, "lens_nm": 102, "stage_xy_um": [-1.22, 0.07], "mean": 14484.6, "contrast": 0.0193}
  {"defocus_nm": 860.396, "size": 512, "lens_nm": 102, "stage_xy_um": [-1.22, 0.07], "mean": 224419.8, "contrast": 2.8279}
  {"defocus_nm": 860.395, "size": 512, "lens_nm": 102, "stage_xy_um": [-1.22, -0.09], "mean": 224419.9, "contrast": 2.8278}
  {"defocus_nm": 860.382, "size": 512, "lens_nm": 102, "stage_xy_um": [-1.35, -0.11], "mean": 224421.5, "contrast": 2.8279}
  {"defocus_nm": 860.384, "size": 512, "lens_nm": 102, "stage_xy_um": [-1.37, -0.24], "mean": 224416.5, "contrast": 2.8279}
  {"defocus_nm": 860.381, "size": 512, "lens_nm": 102, "stage_xy_um": [-1.51, -0.24], "mean": 224416.1, "contrast": 2.8279}

--- seed 2 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': -2535.559519556858}
returned: {"verified": false, "start_lens_defocus_m": -5.153000541292615e-06, "final_lens_defocus_m": -5.153000541292615e-06, "estimated_start_defocus_m": null, "images": 40, "stage_moves": 34, "fits": [{"stage": "blank", "structure": 1.060270513128263}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.0958518889783326}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.0903026221196153}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.068438817002433}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.0611136695607766}, {"stage": "survey", "moves": 6, "arrived
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": -2535.554, "size": 1024, "lens_nm": -5153, "stage_xy_um": [-0.95, -0.81], "mean": 13669.0, "contrast": 0.0199}
  {"defocus_nm": -2535.565, "size": 512, "lens_nm": -5153, "stage_xy_um": [-0.95, -0.81], "mean": 237137.7, "contrast": 2.7409}
  {"defocus_nm": -2535.571, "size": 512, "lens_nm": -5153, "stage_xy_um": [-0.91, -0.96], "mean": 237140.7, "contrast": 2.7409}
  {"defocus_nm": -2535.58, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.02, -0.96], "mean": 237136.9, "contrast": 2.7409}
  {"defocus_nm": -2535.566, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.02, -1.09], "mean": 237138.4, "contrast": 2.7409}
  {"defocus_nm": -2535.556, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.14, -1.09], "mean": 237139.0, "contrast": 2.7409}
  {"defocus_nm": -2535.548, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.14, -1.23], "mean": 237139.6, "contrast": 2.7409}
  {"defocus_nm": -2535.553, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.27, -1.23], "mean": 237140.6, "contrast": 2.7409}
  {"defocus_nm": -2535.565, "size": 1024, "lens_nm": -5153, "stage_xy_um": [-1.27, -1.34], "mean": 13664.8, "contrast": 0.0199}
  {"defocus_nm": -2535.571, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.27, -1.34], "mean": 237135.1, "contrast": 2.741}
  {"defocus_nm": -2535.566, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.24, -1.49], "mean": 237137.1, "contrast": 2.741}
  {"defocus_nm": -2535.577, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.35, -1.49], "mean": 237133.7, "contrast": 2.741}
  {"defocus_nm": -2535.591, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.35, -1.63], "mean": 237132.3, "contrast": 2.741}
  {"defocus_nm": -2535.593, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.47, -1.63], "mean": 237134.1, "contrast": 2.741}
  {"defocus_nm": -2535.591, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.47, -1.76], "mean": 237134.6, "contrast": 2.741}
  {"defocus_nm": -2535.591, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.59, -1.76], "mean": 237137.3, "contrast": 2.7409}
  {"defocus_nm": -2535.592, "size": 1024, "lens_nm": -5153, "stage_xy_um": [-1.59, -1.89], "mean": 13665.2, "contrast": 0.0199}
  {"defocus_nm": -2535.588, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.59, -1.89], "mean": 237137.0, "contrast": 2.7409}
  {"defocus_nm": -2535.585, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.56, -2.04], "mean": 237134.9, "contrast": 2.7409}
  {"defocus_nm": -2535.586, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.42, -2.04], "mean": 237134.9, "contrast": 2.7409}
  {"defocus_nm": -2535.591, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.42, -2.16], "mean": 237138.9, "contrast": 2.7409}
  {"defocus_nm": -2535.589, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.54, -2.16], "mean": 237136.7, "contrast": 2.7409}
  {"defocus_nm": -2535.585, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.54, -2.29], "mean": 237134.0, "contrast": 2.741}
  {"defocus_nm": -2535.592, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.66, -2.29], "mean": 237136.9, "contrast": 2.7409}
  {"defocus_nm": -2535.586, "size": 1024, "lens_nm": -5153, "stage_xy_um": [-1.66, -2.43], "mean": 13666.6, "contrast": 0.0199}
  {"defocus_nm": -2535.589, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.66, -2.43], "mean": 237134.8, "contrast": 2.7409}
  {"defocus_nm": -2535.59, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.63, -2.58], "mean": 237139.0, "contrast": 2.7409}
  {"defocus_nm": -2535.597, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.5, -2.58], "mean": 237139.3, "contrast": 2.7409}
  {"defocus_nm": -2535.601, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.49, -2.69], "mean": 237138.3, "contrast": 2.7409}
  {"defocus_nm": -2535.626, "size": 512, "lens_nm": -5153, "stage_xy_um": [-1.61, -2.69], "mean": 237139.5, "contrast": 2.7409}

--- seed 3 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': 2509.1824551192494}
returned: {"verified": false, "start_lens_defocus_m": 4.258455493928411e-06, "final_lens_defocus_m": 4.258455493928411e-06, "estimated_start_defocus_m": null, "images": 33, "stage_moves": 28, "fits": [{"stage": "blank", "structure": 1.0686525794383082}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.099355028757361}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.0767275019937175}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.0831049368522416}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.0654621280263337}], "elapsed_s": 32.72180771827698}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 2509.193, "size": 1024, "lens_nm": 4258, "stage_xy_um": [-1.66, -1.06], "mean": 14901.8, "contrast": 0.019}
  {"defocus_nm": 2509.189, "size": 512, "lens_nm": 4258, "stage_xy_um": [-1.66, -1.06], "mean": 218361.3, "contrast": 2.8717}
  {"defocus_nm": 2509.186, "size": 512, "lens_nm": 4258, "stage_xy_um": [-1.66, -1.22], "mean": 218366.7, "contrast": 2.8717}
  {"defocus_nm": 2509.186, "size": 512, "lens_nm": 4258, "stage_xy_um": [-1.83, -1.22], "mean": 218367.9, "contrast": 2.8717}
  {"defocus_nm": 2509.191, "size": 512, "lens_nm": 4258, "stage_xy_um": [-1.84, -1.37], "mean": 218363.7, "contrast": 2.8717}
  {"defocus_nm": 2509.19, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.0, -1.37], "mean": 218365.5, "contrast": 2.8717}
  {"defocus_nm": 2509.178, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.0, -1.52], "mean": 218367.6, "contrast": 2.8717}
  {"defocus_nm": 2509.172, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.14, -1.53], "mean": 218364.1, "contrast": 2.8717}
  {"defocus_nm": 2509.187, "size": 1024, "lens_nm": 4258, "stage_xy_um": [-2.15, -1.69], "mean": 14903.2, "contrast": 0.019}
  {"defocus_nm": 2509.185, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.15, -1.69], "mean": 218362.2, "contrast": 2.8717}
  {"defocus_nm": 2509.181, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.16, -1.85], "mean": 218364.9, "contrast": 2.8717}
  {"defocus_nm": 2509.183, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.32, -1.86], "mean": 218365.6, "contrast": 2.8717}
  {"defocus_nm": 2509.18, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.32, -2.02], "mean": 218364.0, "contrast": 2.8717}
  {"defocus_nm": 2509.179, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.47, -2.03], "mean": 218366.6, "contrast": 2.8717}
  {"defocus_nm": 2509.183, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.47, -2.19], "mean": 218363.8, "contrast": 2.8717}
  {"defocus_nm": 2509.192, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.64, -2.2], "mean": 218365.2, "contrast": 2.8717}
  {"defocus_nm": 2509.197, "size": 1024, "lens_nm": 4258, "stage_xy_um": [-2.64, -2.36], "mean": 14906.6, "contrast": 0.019}
  {"defocus_nm": 2509.208, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.64, -2.36], "mean": 218364.6, "contrast": 2.8717}
  {"defocus_nm": 2509.207, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.63, -2.52], "mean": 218365.9, "contrast": 2.8717}
  {"defocus_nm": 2509.202, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.77, -2.53], "mean": 218363.4, "contrast": 2.8717}
  {"defocus_nm": 2509.187, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.77, -2.69], "mean": 218365.7, "contrast": 2.8717}
  {"defocus_nm": 2509.197, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.92, -2.69], "mean": 218364.0, "contrast": 2.8717}
  {"defocus_nm": 2509.19, "size": 512, "lens_nm": 4258, "stage_xy_um": [-2.92, -2.84], "mean": 218363.9, "contrast": 2.8717}
  {"defocus_nm": 2509.18, "size": 512, "lens_nm": 4258, "stage_xy_um": [-3.08, -2.84], "mean": 218363.9, "contrast": 2.8717}
  {"defocus_nm": 2509.176, "size": 1024, "lens_nm": 4258, "stage_xy_um": [-3.08, -2.99], "mean": 14904.8, "contrast": 0.019}
  {"defocus_nm": 2509.183, "size": 512, "lens_nm": 4258, "stage_xy_um": [-3.08, -2.99], "mean": 218365.8, "contrast": 2.8717}
  {"defocus_nm": 2509.18, "size": 512, "lens_nm": 4258, "stage_xy_um": [-3.09, -3.15], "mean": 218367.6, "contrast": 2.8717}
  {"defocus_nm": 2509.168, "size": 512, "lens_nm": 4258, "stage_xy_um": [-3.25, -3.16], "mean": 218369.1, "contrast": 2.8717}
  {"defocus_nm": 2509.173, "size": 512, "lens_nm": 4258, "stage_xy_um": [-3.25, -3.32], "mean": 218365.1, "contrast": 2.8717}
  {"defocus_nm": 2509.176, "size": 512, "lens_nm": 4258, "stage_xy_um": [-3.41, -3.33], "mean": 218365.7, "contrast": 2.8717}

--- seed 1 on hole (pass): start {'defocus_nm': 1038.0427032417067}
returned: {"verified": true, "start_lens_defocus_m": 2.7952877080283525e-07, "final_lens_defocus_m": -7.644712291971649e-07, "estimated_start_defocus_m": 1.044e-06, "images": 22, "stage_moves": 14, "fits": [{"stage": "blank", "structure": 1.070132815230645}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "blank", "structure": 1.0686689597261005}, {"stage": "survey", "moves": 7, "arrived": false}, {"stage": "wide", "joint": {"z": -1048.0, "phi": -0.024999999999999994, "r2": 0.9972543162050719, "margin": 129.0322043980127, "edge": false}}, {"stage": "bracket", "joint": {"z": -1044.0, "phi": 0.0, "r2": 0.9970539859725502, "margin": 181.16605721685463, "edge": false}, "independent": {"z": -1
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 1038.061, "size": 1024, "lens_nm": 280, "stage_xy_um": [4.03, -2.61], "mean": 14515.6, "contrast": 0.0193}
  {"defocus_nm": 1038.044, "size": 512, "lens_nm": 280, "stage_xy_um": [4.03, -2.61], "mean": 223759.8, "contrast": 2.8326}
  {"defocus_nm": 1038.058, "size": 512, "lens_nm": 280, "stage_xy_um": [4.04, -2.77], "mean": 223756.6, "contrast": 2.8326}
  {"defocus_nm": 1038.058, "size": 512, "lens_nm": 280, "stage_xy_um": [3.91, -2.76], "mean": 223760.1, "contrast": 2.8326}
  {"defocus_nm": 1038.064, "size": 512, "lens_nm": 280, "stage_xy_um": [3.89, -2.89], "mean": 223757.3, "contrast": 2.8326}
  {"defocus_nm": 1038.08, "size": 512, "lens_nm": 280, "stage_xy_um": [3.75, -2.88], "mean": 223761.7, "contrast": 2.8326}
  {"defocus_nm": 1038.088, "size": 512, "lens_nm": 280, "stage_xy_um": [3.73, -3.01], "mean": 223760.0, "contrast": 2.8326}
  {"defocus_nm": 1038.096, "size": 512, "lens_nm": 280, "stage_xy_um": [3.59, -3.0], "mean": 223763.3, "contrast": 2.8326}
  {"defocus_nm": 1038.091, "size": 1024, "lens_nm": 280, "stage_xy_um": [3.6, -3.13], "mean": 14521.2, "contrast": 0.0193}
  {"defocus_nm": 1038.09, "size": 512, "lens_nm": 280, "stage_xy_um": [3.6, -3.13], "mean": 223758.1, "contrast": 2.8326}
  {"defocus_nm": 1038.108, "size": 512, "lens_nm": 280, "stage_xy_um": [3.6, -3.29], "mean": 223757.8, "contrast": 2.8326}
  {"defocus_nm": 1038.119, "size": 512, "lens_nm": 280, "stage_xy_um": [3.46, -3.31], "mean": 223755.7, "contrast": 2.8326}
  {"defocus_nm": 1038.117, "size": 512, "lens_nm": 280, "stage_xy_um": [3.47, -3.44], "mean": 223752.0, "contrast": 2.8326}
  {"defocus_nm": 1038.121, "size": 512, "lens_nm": 280, "stage_xy_um": [3.34, -3.46], "mean": 223755.0, "contrast": 2.8326}
  {"defocus_nm": 1038.127, "size": 512, "lens_nm": 280, "stage_xy_um": [3.32, -3.6], "mean": 223752.8, "contrast": 2.8326}
  {"defocus_nm": 1038.132, "size": 512, "lens_nm": 280, "stage_xy_um": [3.18, -3.6], "mean": 223749.9, "contrast": 2.8326}
  {"defocus_nm": 1038.12, "size": 1024, "lens_nm": 280, "stage_xy_um": [3.19, -3.73], "mean": 14508.0, "contrast": 0.0837}
  {"defocus_nm": 138.129, "size": 1024, "lens_nm": -620, "stage_xy_um": [3.19, -3.73], "mean": 14285.5, "contrast": 0.0614}
  {"defocus_nm": 2344.135, "size": 1024, "lens_nm": 1580, "stage_xy_um": [3.19, -3.73], "mean": 14841.4, "contrast": 0.1004}
  {"defocus_nm": -809.844, "size": 1024, "lens_nm": -1568, "stage_xy_um": [3.19, -3.73], "mean": 14056.0, "contrast": 0.0807}
  {"defocus_nm": 596.155, "size": 1024, "lens_nm": -168, "stage_xy_um": [3.19, -3.73], "mean": 14397.5, "contrast": 0.0768}
  {"defocus_nm": -9.844, "size": 1024, "lens_nm": -768, "stage_xy_um": [3.19, -3.73], "mean": 14250.7, "contrast": 0.02}

Find the cause of the failures in the evidence, then write the repaired complete file.