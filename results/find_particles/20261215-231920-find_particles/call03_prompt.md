# Task
name: find_particles
goal: 'Find every particle whose equivalent diameter lies in size_nm [min, max] and whose aspect ratio (length /
  diameter) lies in aspect [min, max], within a 6 x 6 um box centred on the start position, in a powder of MgO cubes,
  Au spheres and ZnO needles. Return {''positions_nm'': [[x, y], ...]} in specimen coordinates (nm).'
success: F1 >= 0.6, a match being within half a particle size + 5 nm
parameters:
  size_nm: '[min, max]'
  aspect: '[min, max]'
time_limit_s: 400
starting_settings: 'Found by operating the twin by hand on starts 1 and 2 (ground truth was used to find them; a
  skill may use them as constants). Magnification 8300x (field 7.15 um) holds the whole box in one image, so no
  stage move is needed. C2 intensity 0.70 lights it evenly. Defocus about -16 um from focus is best: every particle
  of every material gets a closed dark outline with a white rim; at 4 um thick cubes break up, in focus most particles
  are invisible. One 2048 image, 1 s, is enough (3.5 nm per pixel). Detection: divide by a wide local mean, smooth
  by 0.5 pixel, threshold 5 robust sigma below the median, close 1 pixel, fill holes, label. This sees about 97
  % of all particles. Length and width from second moments, sqrt(12 * eigenvalue). Round (length/width < 1.5): edge
  = sqrt(area) - 5 nm, equivalent diameter 1.2407 * edge. Needles (ratio >= 2.6): (1.5 * width^2 * length)^(1/3).
  Image to specimen at 8300x: with u = (column - centre) * px, v = -(row - centre) * px and t = 276.5 degrees, x
  = x0 + u cos t + v sin t, y = y0 - u sin t + v cos t.'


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
- illumination, all read and write: m.optics.intensity (C2 lens, 0 to 1; changes the size of the beam on the specimen);
  m.optics.deflectors.beam_shift = Point(x, y) (m, start offsets of order 1 um);
  m.optics.stigmators.condenser_stigmator = Point(x, y) (no unit, start errors of order 0.1 to 1);
  m.optics.aperture_mechanisms.C2.position = Point(x, y) (m, start errors of order 10 um; the reading at the start is not the error).
  Read a Point with .x and .y.
- coordinates: specimen coordinates in nm are stage coordinates (1e9 * stage.position.x, .y). The image axes may be flipped or rotated
  against them, and the angle can change with magnification. The stage is imprecise: an x or y move really travels about 0.7 to 1.05
  of the command, at random, and the reading does not show it. The errors add up, so move as little as possible, and measure real
  travel from the overlap of images where it matters. Tilt and lens changes do not cause this. Nanoparticles are almost invisible in focus at 20 kx; they show at about 50 kx with about 1 um of defocus.

# Score
success rate / (1 + mean run time / 300 s), on seeds you have not seen.

For this task the hidden error of the stage at the start is taken out of the score: return positions as if stage.position at the start were exactly the centre of the view, and do not move the stage in x or y.

# Your latest version (v02)
```python
import math
import time
import numpy as np
from scipy import ndimage as ndi
from skimage.measure import label, regionprops
from skimage.morphology import disk
from skimage.segmentation import watershed
from skimage.feature import peak_local_max
from autoscript_tem_microscope_client.enumerations import CameraType

SKILL = {
    "name": "find_particles",
    "task": "find_particles",
    "instrument": "TEM",
    "description": "Takes one in-focus check image and one underfocused overview, selects particles by "
                   "equivalent diameter and aspect ratio; runs a through-focus series only if the "
                   "focus check fails.",
    "parameters": {"size_nm": "[min, max]", "aspect": "[min, max]"},
}

MAG = 8300.0
C2 = 0.70
UNDERFOCUS_UM = 16.0
# Image to specimen calibration at 8300x.
ANGLE_DEG = 276.28
SCALE = 0.9987
VIEW_OFFSET_NM = (-8.5, -6.0)   # view centre at 8300x minus start position
HALF_BOX_NM = 3000.0
STEP_UM = 6.0
# Contrast grows about linearly with |defocus|: a ratio of 0.25 between the
# start focus and 16 um underfocus means a focus error of about 3 um.
FOCUS_RATIO_MAX = 0.25


def grab(m, size, exposure):
    r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exposure)
    px = float(r.metadata.binary_result.pixel_size.x) * 1e9
    return np.asarray(r.data, dtype=np.float32), px


def evenness(im):
    """Darkest / brightest block of a 8 x 8 grid of block medians."""
    n = im.shape[0] // 8
    b = np.array([[np.median(im[i * n:(i + 1) * n, j * n:(j + 1) * n])
                   for j in range(8)] for i in range(8)])
    return float(b.min() / max(b.max(), 1e-6)), float(b.mean())


def contrast(im):
    """Variance of fine detail relative to the local brightness."""
    bg = np.maximum(ndi.gaussian_filter(im, 15), 1e-3)
    f = im / bg
    g = ndi.gaussian_filter(f, 0.7) - ndi.gaussian_filter(f, 3.0)
    return float(np.var(np.clip(g, -0.2, 0.2)))


def rms_contrast(im):
    """Standard deviation of the image divided by its wide local mean."""
    bg = np.maximum(ndi.uniform_filter(im, 51), 1e-3)
    return float(np.std(im / bg))


def bin2(im):
    n = im.shape[0] // 2 * 2
    k = im.shape[1] // 2 * 2
    return im[:n, :k].reshape(n // 2, 2, k // 2, 2).mean(axis=(1, 3))


def fit_focus(d, v):
    """Symmetric, saturating well: a + b s^2 / (1 + s^2 / w^2), s = d - c."""
    d = np.asarray(d, float)
    v = np.asarray(v, float)
    scale = max(float(v.max()), 1e-12)
    y = v / scale
    best = None
    for w in (3.0, 5.0, 8.0, 12.0, 20.0, 40.0):
        for c in np.arange(d.min(), d.max() + 0.01, 0.25):
            s2 = (d - c) ** 2
            q = s2 / (1.0 + s2 / w ** 2)
            q0 = q - q.mean()
            den = float((q0 ** 2).sum())
            if den <= 0:
                continue
            b = float((q0 * (y - y.mean())).sum()) / den
            if b <= 0:
                continue
            res = float(((y - y.mean() - b * q0) ** 2).sum())
            if best is None or res < best[0]:
                best = (res, float(c), w)
    if best is None:
        return None, 0.0
    tot = max(float(((y - y.mean()) ** 2).sum()), 1e-12)
    return best[1], 1.0 - best[0] / tot


def focus_series(m, base, first):
    """Full through-focus series; returns centre (um from base), ok, info."""
    scan = {0.0: contrast(first)}

    def measure(rel):
        rel = round(float(rel), 2)
        if rel not in scan:
            m.optics.focusing.tem.defocus = base + rel * 1e-6
            scan[rel] = contrast(grab(m, 1024, 0.5)[0])

    for k in (-3, -2, -1, 1, 2, 3):
        measure(k * STEP_UM)
    centre, r2 = None, 0.0
    for attempt in range(4):
        ds = sorted(scan)
        vs = [scan[d] for d in ds]
        centre, r2 = fit_focus(ds, vs)
        guess = centre if centre is not None else ds[int(np.argmin(vs))]
        low = guess < ds[0] + STEP_UM
        high = guess > ds[-1] - STEP_UM
        if attempt == 3 or not (low or high):
            break
        for k in (1, 2):
            measure(ds[0] - k * STEP_UM if low else ds[-1] + k * STEP_UM)
    if centre is not None:
        measure(centre - 3.0)
        measure(centre + 3.0)
        ds = sorted(scan)
        centre, r2 = fit_focus(ds, [scan[d] for d in ds])
    ds = sorted(scan)
    vs = np.array([scan[d] for d in ds])
    rise = float(vs.max() / max(vs.min(), 1e-12))
    ok = (centre is not None and r2 > 0.75 and rise > 1.15
          and ds[0] + 3 < centre < ds[-1] - 3)
    if centre is None:
        centre = float(ds[int(np.argmin(vs))])
    info = dict(focus_fit_r2=round(r2, 3), focus_rise=round(rise, 3),
                focus_scan=[[d, float("%.4g" % scan[d])] for d in ds])
    return centre, bool(ok), info


def shape_of(coords):
    """Centre, length and width (pixels) of a set of pixels."""
    c = coords.mean(axis=0)
    q = coords - c
    cov = q.T @ q / len(coords) + np.eye(2) / 12.0
    e, vec = np.linalg.eigh(cov)
    return c, math.sqrt(12 * e[1]), math.sqrt(12 * e[0]), vec[:, 1]


def solidity_of(mask):
    p = regionprops(mask.astype(np.uint8))
    return float(p[0].solidity) if p else 0.0


def split_mask(mask):
    """Split touching particles at the necks of the distance map."""
    dist = ndi.gaussian_filter(ndi.distance_transform_edt(mask), 0.7)
    md = max(2, int(round(0.6 * dist.max())))
    pk = peak_local_max(dist, min_distance=md, threshold_abs=0.4 * dist.max(),
                        labels=mask.astype(np.int32), exclude_border=False)
    if len(pk) < 2:
        return [np.argwhere(mask)]
    mk = np.zeros(mask.shape, np.int32)
    for i, (r, c) in enumerate(pk):
        mk[r, c] = i + 1
    lab = watershed(-dist, mk, mask=mask)
    out = [np.argwhere(lab == i) for i in range(1, len(pk) + 1)]
    return [o for o in out if len(o) >= 8]


def detect(im, want_round):
    """List of (row, col, area, length, width), all in pixels."""
    bg = np.maximum(ndi.uniform_filter(im, 101), 1e-3)
    f = ndi.gaussian_filter(im / bg, 0.5)
    med = float(np.median(f))
    sig = 1.4826 * float(np.median(np.abs(f - med)))
    mask = f < med - 5.0 * max(sig, 1e-6)
    mask = ndi.binary_closing(mask, iterations=1) | mask
    mask = ndi.binary_fill_holes(mask)
    out = []
    for p in regionprops(label(mask, connectivity=2)):
        if p.area < 8:
            continue
        off = np.array(p.bbox[:2], float)
        coords = np.argwhere(p.image)
        parts = [coords]
        if p.area >= 40:
            c, L, W, ax = shape_of(coords.astype(float))
            ratio = L / W
            sol = float(p.solidity)
            if sol < 0.85:
                # An open outline: close it locally before splitting.
                pad = np.pad(p.image, 5)
                cl = ndi.binary_fill_holes(ndi.binary_closing(pad, structure=disk(2)))
                if cl.sum() > 1.25 * p.area and solidity_of(cl) > 0.85:
                    parts = [np.argwhere(cl) - 5]
                elif p.area >= 80:
                    parts = [q - 1 for q in split_mask(np.pad(p.image, 1))]
            elif want_round and 1.5 <= ratio < 2.6 and p.area >= 80:
                parts = [q - 1 for q in split_mask(np.pad(p.image, 1))]
                if len(parts) < 2:
                    s = (coords - c) @ ax
                    parts = [coords[s < 0], coords[s >= 0]]
        for q in parts:
            if len(q) < 8:
                continue
            c, L, W, ax = shape_of(q.astype(float))
            out.append((c[0] + off[0], c[1] + off[1], float(len(q)), L, W))
    return out, sig


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    size = params.get("size_nm") or [0.0, 1e9]
    asp = params.get("aspect") or [0.0, 1e9]
    smin, smax = float(size[0]), float(size[1])
    amin, amax = float(asp[0]), float(asp[1])
    want_round = amin <= 1.1 and amax >= 1.0

    pos = m.specimen.stage.position
    x0, y0 = float(pos.x) * 1e9, float(pos.y) * 1e9
    mag0 = m.optics.magnification.value
    int0 = float(m.optics.intensity)
    df0 = float(m.optics.focusing.tem.defocus)
    info = {}
    try:
        vals = list(m.optics.magnification.available_values)
        target = min(vals, key=lambda v: abs(float(v.nominal) - MAG))
        m.optics.magnification.value = target
        info["magnification"] = float(target.nominal)
        mag_ok = abs(float(target.nominal) / MAG - 1.0) < 0.03

        # Illumination: keep the known value unless the view is unevenly lit.
        m.optics.intensity = C2
        base = float(m.optics.focusing.tem.defocus)
        first, px = grab(m, 1024, 0.5)
        even, level = evenness(first)
        c2 = C2
        if even < 0.5:
            tried = [(even, C2, first)]
            for trial in (0.76, 0.82, 0.64, 0.90):
                m.optics.intensity = trial
                im2, px = grab(m, 1024, 0.5)
                e2, l2 = evenness(im2)
                if l2 > 5:
                    tried.append((e2, trial, im2))
                if e2 >= 0.6 and l2 > 5:
                    break
            even, c2, first = max(tried, key=lambda q: q[0])
            m.optics.intensity = c2
        info["intensity"] = c2

        # The measuring image, taken at once so that drift stays small.
        m.optics.focusing.tem.defocus = base - UNDERFOCUS_UM * 1e-6
        im, px = grab(m, 2048, 1.0)

        # Focus check: the start must show far less contrast than this image.
        c_start = rms_contrast(first)
        c_under = rms_contrast(bin2(im))
        ratio_f = c_start / max(c_under, 1e-9)
        focus_ok = ratio_f < FOCUS_RATIO_MAX and c_under > 0.03
        info.update(contrast_start=round(c_start, 4),
                    contrast_under=round(c_under, 4),
                    focus_ratio=round(ratio_f, 3), focus_series_run=False)
        if not focus_ok:
            centre, focus_ok, finfo = focus_series(m, base, first)
            info.update(finfo)
            info.update(focus_series_run=True, focus_rel_um=round(centre, 2))
            m.optics.focusing.tem.defocus = base + (centre - UNDERFOCUS_UM) * 1e-6
            im, px = grab(m, 2048, 1.0)
        even, level = evenness(im)
    finally:
        m.optics.magnification.value = mag0
        m.optics.intensity = int0
        m.optics.focusing.tem.defocus = df0

    objs, sig = detect(im, want_round)
    t = math.radians(ANGLE_DEG)
    ct, st = math.cos(t), math.sin(t)
    cr, cc = (im.shape[0] - 1) / 2.0, (im.shape[1] - 1) / 2.0
    found, all_d, all_r = [], [], []
    for row, col, area, L, W in objs:
        ratio = L / W
        if ratio < 1.5:
            d = 1.2407 * (math.sqrt(area) * px - 5.0)
            shape_ok = want_round
        else:
            d = (1.5 * (W * px) ** 2 * (L * px)) ** (1.0 / 3.0)
            # The outline adds to the width, so the measured ratio reads low.
            shape_ok = 0.87 * amin <= ratio <= 1.1 * amax
            if ratio < 2.6 and amin >= 2.95:
                shape_ok = False
        all_d.append(d)
        all_r.append(ratio)
        if not shape_ok or not (smin <= d <= smax):
            continue
        u = (col - cc) * px * SCALE
        v = -(row - cr) * px * SCALE
        dx = u * ct + v * st + VIEW_OFFSET_NM[0]
        dy = -u * st + v * ct + VIEW_OFFSET_NM[1]
        if abs(dx) <= HALF_BOX_NM and abs(dy) <= HALF_BOX_NM:
            found.append([float(x0 + dx), float(y0 + dy)])

    n = len(objs)
    if n:
        r = np.array(all_r)
        info["diameter_percentiles_nm"] = [
            round(float(q), 1) for q in np.percentile(all_d, [5, 25, 50, 75, 95])]
        info["n_round"] = int((r < 1.5).sum())
        info["n_between"] = int(((r >= 1.5) & (r < 2.6)).sum())
        info["n_needle"] = int((r >= 2.6).sum())
    info.update(n_detected=n, n_selected=len(found), pixel_nm=round(px, 4),
                noise_sigma=round(float(sig), 5), final_evenness=round(even, 3),
                final_level=round(level, 1), seconds=round(time.time() - t0, 1))
    covers = px * im.shape[0] >= 2 * HALF_BOX_NM
    verified = bool(mag_ok and focus_ok and covers and even > 0.4
                    and n >= 10 and len(found) > 0)
    return {"positions_nm": found, "verified": verified, "diagnostics": info}

```

# Evidence
## Validation seeds (new to the skill)
pass rate 0.53, mean time 65.3 s, score 0.438
seed 21: pass, 49.2 s, 11 images, check {"true": 424, "found": 430, "matched": 349, "f1": 0.8173302107728336, "stage_error_removed_nm": [-145, -32]}
seed 22: FAIL, 47.3 s, 11 images, check {"true": 40, "found": 14, "matched": 11, "f1": 0.40740740740740744, "stage_error_removed_nm": [-23, 150]}
seed 23: FAIL, 49.9 s, 11 images, check {"true": 285, "found": 326, "matched": 164, "f1": 0.5368248772504092, "stage_error_removed_nm": [-282, 76]}
seed 24: FAIL, 55.4 s, 11 images, check {"true": 37, "found": 18, "matched": 13, "f1": 0.4727272727272727, "stage_error_removed_nm": [356, 293]}
seed 25: FAIL, 45.7 s, 11 images, check {"true": 317, "found": 359, "matched": 176, "f1": 0.5207100591715975, "stage_error_removed_nm": [513, 441]}
seed 26: pass, 50.0 s, 11 images, check {"true": 308, "found": 211, "matched": 187, "f1": 0.7206165703275529, "stage_error_removed_nm": [228, 293]}
seed 27: pass, 68.9 s, 11 images, check {"true": 156, "found": 136, "matched": 120, "f1": 0.8219178082191781, "stage_error_removed_nm": [43, 178]}
seed 28: pass, 47.0 s, 11 images, check {"true": 169, "found": 129, "matched": 118, "f1": 0.7919463087248322, "stage_error_removed_nm": [-128, 120]}
seed 29: FAIL, 67.0 s, 11 images, check {"true": 278, "found": 339, "matched": 24, "f1": 0.07779578606158832, "stage_error_removed_nm": [667, 393]}
seed 30: pass, 53.6 s, 11 images, check {"true": 296, "found": 211, "matched": 194, "f1": 0.7652859960552268, "stage_error_removed_nm": [477, 442]}
seed 31: pass, 72.3 s, 11 images, check {"true": 406, "found": 430, "matched": 339, "f1": 0.8110047846889953, "stage_error_removed_nm": [539, 370]}
seed 32: pass, 80.9 s, 11 images, check {"true": 417, "found": 434, "matched": 276, "f1": 0.6486486486486486, "stage_error_removed_nm": [529, -216]}
seed 33: pass, 50.5 s, 11 images, check {"true": 153, "found": 117, "matched": 108, "f1": 0.8000000000000002, "stage_error_removed_nm": [0, -206]}
seed 34: FAIL, 111.5 s, 11 images, check {"true": 226, "found": 266, "matched": 2, "f1": 0.008130081300813009, "stage_error_removed_nm": [109, -592]}
seed 35: FAIL, 130.5 s, 11 images, check {"true": 36, "found": 17, "matched": 13, "f1": 0.490566037735849, "stage_error_removed_nm": [-156, -271]}

--- seed 22 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 2.923909919802992}
returned: {"positions_nm": [[-3412.6685634934825, 630.3678725323632], [-2984.469214245513, -857.459181684337], [-2578.964934369759, -292.3185306958309], [-2298.9973793129952, -1140.7002796084332], [-2472.8330952829024, -3639.1805997219335], [-1881.0257962295398, 674.4643377632474], [-1440.8797448554687, -1687.5299681659833], [-390.52655886013525, 327.9526673172875], [-573.6593922536704, -1808.9460426290732], [-246.3464370260287, -679.234946627352], [1462.979420778033, -3636.747007416552], [1718.1557539480275, -2309.315242799931], [1983.6312481864659, -2760.3261530003847], [2270.4455609341126, -297.87638769531543]], "verified": true, "diagnostics": {"magnification": 8300.0, "intensity": 0.7, "contrast_
parameters: {"size_nm": [40.0, 120.0], "aspect": [3.0, 50.0]}
true particles (the skill cannot see them): {"centre_nm": [-544, -1039], "true_count": 40, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[-254, -680, 45.3, 5.0], [-1069, -937, 48.7, 5.0], [-4, -968, 41.6, 5.0], [91, -969, 66.1, 5.0], [-582, -1811, 49.7, 5.0], [-1396, -881, 40.5, 5.0], [-727, -1921, 45.3, 5.0], [-785, -1913, 40.5, 5.0], [-1450, -1690, 46.7, 5.0], [-1654, -830, 46.8, 5.0], [565, -780, 42.3, 5.0], [-1711, -2313, 46.3, 5.0], [-1268, 538, 40.7, 5.0], [-2309, -1142, 70.3, 5.0]], "found, with the step to the nearest true particle [x, y, dx, dy], best and worst": [[-246, -679, -7, -1], [1718, -2309, -7, -2], [-3413, 630, -7, -3], [-574, -1809, -8, -2], [-1881, 674, -9, 0], [-2579, -292, -9, -1], [1463, -3637, -9, -1], [1984, -2760, -9, -1], [2270, -298, -9, -2], [-2299, -1141, -10, -1], [-1441, -1688, -10, -2], [-2984, -857, -42, -1], [-2473, -3639, 23, -54], [-391, 328, -877, 210]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 2.927, "size": 1024, "lens_nm": 0, "stage_xy_um": [-0.52, -1.19], "mean": 35030.0, "contrast": 0.0126, "true_view_centre_minus_stage_reading_nm": [-34, 142]}
  {"beamShift": 0.031, "defocus_nm": -16003.04, "size": 2048, "lens_nm": -16000, "stage_xy_um": [-0.52, -1.19], "mean": 18016.0, "contrast": 0.0538, "true_view_centre_minus_stage_reading_nm": [-32, 143]}
  {"beamShift": 0.031, "defocus_nm": -18003.052, "size": 1024, "lens_nm": -18000, "stage_xy_um": [-0.52, -1.19], "mean": 36067.3, "contrast": 0.1623, "true_view_centre_minus_stage_reading_nm": [-33, 143]}
  {"beamShift": 0.031, "defocus_nm": -11997.03, "size": 1024, "lens_nm": -12000, "stage_xy_um": [-0.52, -1.19], "mean": 35706.9, "contrast": 0.1124, "true_view_centre_minus_stage_reading_nm": [-35, 142]}
  {"beamShift": 0.031, "defocus_nm": -5997.041, "size": 1024, "lens_nm": -6000, "stage_xy_um": [-0.52, -1.19], "mean": 35370.8, "contrast": 0.0541, "true_view_centre_minus_stage_reading_nm": [-36, 142]}
  {"beamShift": 0.031, "defocus_nm": 6002.944, "size": 1024, "lens_nm": 6000, "stage_xy_um": [-0.52, -1.19], "mean": 34674.4, "contrast": 0.0569, "true_view_centre_minus_stage_reading_nm": [-39, 141]}
  {"beamShift": 0.031, "defocus_nm": 12002.939, "size": 1024, "lens_nm": 12000, "stage_xy_um": [-0.52, -1.19], "mean": 34316.3, "contrast": 0.119, "true_view_centre_minus_stage_reading_nm": [-41, 141]}
  {"beamShift": 0.031, "defocus_nm": 18002.926, "size": 1024, "lens_nm": 18000, "stage_xy_um": [-0.52, -1.19], "mean": 33979.2, "contrast": 0.1698, "true_view_centre_minus_stage_reading_nm": [-43, 140]}
  {"beamShift": 0.031, "defocus_nm": -2503.067, "size": 1024, "lens_nm": -2500, "stage_xy_um": [-0.52, -1.19], "mean": 35145.5, "contrast": 0.0276, "true_view_centre_minus_stage_reading_nm": [-40, 142]}
  {"beamShift": 0.031, "defocus_nm": 3502.943, "size": 1024, "lens_nm": 3500, "stage_xy_um": [-0.52, -1.19], "mean": 34813.8, "contrast": 0.0349, "true_view_centre_minus_stage_reading_nm": [-42, 141]}
  {"beamShift": 0.031, "defocus_nm": -15503.038, "size": 2048, "lens_nm": -15500, "stage_xy_um": [-0.52, -1.19], "mean": 18000.2, "contrast": 0.0524, "true_view_centre_minus_stage_reading_nm": [-40, 142]}

--- seed 23 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 2.9576611768346233}
returned: {"positions_nm": [[-2440.5814291883025, 3628.8747703531862], [-2514.682759895596, 899.6701390163404], [-2385.6027808991157, 1708.0387483076493], [-2381.7177168288936, 1692.4373167775707], [-2377.535815220368, 1669.9920685457882], [-2389.147976706876, 1723.2651899402485], [-2131.3254456678997, 3492.747266522414], [-2454.416258368935, 578.2624884594272], [-2359.972244383457, 1361.7341986583642], [-2363.8948183071197, 1233.0503696046999], [-2355.9783392615873, 809.5267808533398], [-2251.45059880835, 1146.0779197697339], [-2054.2860232993785, 2909.8554959667817], [-2391.148517969683, -306.7455376566419], [-2121.944343663223, 1780.343938995179], [-1982.1427457056361, 2555.8332060425537], [-2220.9
parameters: {"size_nm": [10.0, 30.0], "aspect": [1.0, 1.6]}
true particles (the skill cannot see them): {"centre_nm": [480, 633], "true_count": 285, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[379, 902, 10.3, 1.0], [786, 606, 21.2, 1.0], [475, 200, 15.2, 1.0], [46, 637, 12.5, 1.0], [60, 783, 16.4, 1.0], [45, 512, 11.2, 1.0], [663, 136, 10.2, 1.0], [240, 1203, 29.8, 1.0], [1112, 428, 27.2, 1.0], [1102, 357, 17.1, 1.0], [145, 6, 17.4, 1.0], [319, 1350, 25.8, 1.0], [959, 58, 28.6, 1.0], [452, -202, 15.1, 1.0]], "found, with the step to the nearest true particle [x, y, dx, dy], best and worst": [[-2441, 3629, 0, 2], [-2131, 3493, -2, 3], [836, -1027, -4, 4], [-1617, 3099, -3, 5], [-1372, 3534, -3, 5], [-1027, 3460, -3, 5], [-557, 3502, -3, 5], [847, -494, -3, 5], [2905, -2340, -347, 128], [-864, 3118, -167, 348], [2381, -1560, -336, -191], [-844, 3111, -187, 355], [-823, 3105, -208, 360], [-2184, -2252, -50, 440]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 2.957, "size": 1024, "lens_nm": 0, "stage_xy_um": [0.76, 0.56], "mean": 35024.4, "contrast": 0.0126, "true_view_centre_minus_stage_reading_nm": [-293, 69]}
  {"beamShift": 0.031, "defocus_nm": -16003.007, "size": 2048, "lens_nm": -16000, "stage_xy_um": [0.76, 0.56], "mean": 18025.9, "contrast": 0.0536, "true_view_centre_minus_stage_reading_nm": [-290, 71]}
  {"beamShift": 0.031, "defocus_nm": -18003.029, "size": 1024, "lens_nm": -18000, "stage_xy_um": [0.76, 0.56], "mean": 36097.8, "contrast": 0.1638, "true_view_centre_minus_stage_reading_nm": [-291, 72]}
  {"beamShift": 0.031, "defocus_nm": -11997.011, "size": 1024, "lens_nm": -12000, "stage_xy_um": [0.76, 0.56], "mean": 35735.9, "contrast": 0.1123, "true_view_centre_minus_stage_reading_nm": [-292, 72]}
  {"beamShift": 0.031, "defocus_nm": -5997.044, "size": 1024, "lens_nm": -6000, "stage_xy_um": [0.76, 0.56], "mean": 35398.1, "contrast": 0.0552, "true_view_centre_minus_stage_reading_nm": [-293, 73]}
  {"beamShift": 0.031, "defocus_nm": 6002.953, "size": 1024, "lens_nm": 6000, "stage_xy_um": [0.76, 0.56], "mean": 34704.2, "contrast": 0.0547, "true_view_centre_minus_stage_reading_nm": [-296, 73]}
  {"beamShift": 0.031, "defocus_nm": 12002.972, "size": 1024, "lens_nm": 12000, "stage_xy_um": [0.76, 0.56], "mean": 34347.3, "contrast": 0.1154, "true_view_centre_minus_stage_reading_nm": [-297, 73]}
  {"beamShift": 0.031, "defocus_nm": 18002.987, "size": 1024, "lens_nm": 18000, "stage_xy_um": [0.76, 0.56], "mean": 34008.2, "contrast": 0.1716, "true_view_centre_minus_stage_reading_nm": [-299, 73]}
  {"beamShift": 0.031, "defocus_nm": -2503.015, "size": 1024, "lens_nm": -2500, "stage_xy_um": [0.76, 0.56], "mean": 35184.5, "contrast": 0.028, "true_view_centre_minus_stage_reading_nm": [-296, 75]}
  {"beamShift": 0.031, "defocus_nm": 3502.99, "size": 1024, "lens_nm": 3500, "stage_xy_um": [0.76, 0.56], "mean": 34811.5, "contrast": 0.0374, "true_view_centre_minus_stage_reading_nm": [-298, 75]}
  {"beamShift": 0.031, "defocus_nm": -15503.004, "size": 2048, "lens_nm": -15500, "stage_xy_um": [0.76, 0.56], "mean": 18017.0, "contrast": 0.0522, "true_view_centre_minus_stage_reading_nm": [-295, 77]}

--- seed 24 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 2.978904633919027}
returned: {"positions_nm": [[-3226.6544621642233, 1739.796762314421], [-2978.9953549557013, -859.7196388568108], [-2741.064338668525, -205.9023115064502], [-2573.335342835373, -294.48335113695407], [-2774.07182417928, -2552.125625583917], [-2294.2556549168667, -1142.8001933098544], [-1697.6519732721983, -2314.0447067415444], [-1437.3032544804935, -1689.9301202276288], [-1054.2575420708906, -937.0235065567148], [-567.508377433335, -1811.3558375148764], [-240.05812639971225, -680.9382254287578], [2.669016930083501, -791.1763790174952], [74.41490168069788, -944.0773921774208], [578.0471472833416, -779.9553466158083], [1725.9826138425308, -2312.672389135885], [2184.060916720773, 506.1249940298963], [1990.
parameters: {"size_nm": [40.0, 120.0], "aspect": [3.0, 50.0]}
true particles (the skill cannot see them): {"centre_nm": [-308, -71], "true_count": 37, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[-254, -680, 45.3, 5.0], [-4, -968, 41.6, 5.0], [91, -969, 66.1, 5.0], [655, 264, 67.9, 5.0], [565, -780, 42.3, 5.0], [-1268, 538, 40.7, 5.0], [-1069, -937, 48.7, 5.0], [987, 298, 42.7, 5.0], [-1396, -881, 40.5, 5.0], [841, 713, 54.0, 5.0], [-1654, -830, 46.8, 5.0], [-1890, 675, 47.3, 5.0], [-582, -1811, 49.7, 5.0], [-727, -1921, 45.3, 5.0]], "found, with the step to the nearest true particle [x, y, dx, dy], best and worst": [[-3227, 1740, -11, 1], [-1437, -1690, -13, 0], [578, -780, -13, 0], [2184, 506, -13, 1], [-568, -1811, -14, 0], [-240, -681, -14, 0], [-2573, -294, -14, 1], [-1698, -2314, -14, 1], [74, -944, 16, -25], [-2979, -860, -47, 1], [-2741, -206, 153, -87], [3, -791, -7, -176], [-2774, -2552, 487, 385], [2681, 2863, -1801, -95]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 2.972, "size": 1024, "lens_nm": 0, "stage_xy_um": [-0.66, -0.36], "mean": 35050.9, "contrast": 0.0125, "true_view_centre_minus_stage_reading_nm": [345, 286]}
  {"beamShift": 0.031, "defocus_nm": -16003.009, "size": 2048, "lens_nm": -16000, "stage_xy_um": [-0.66, -0.36], "mean": 18030.0, "contrast": 0.0535, "true_view_centre_minus_stage_reading_nm": [346, 286]}
  {"beamShift": 0.031, "defocus_nm": -18002.994, "size": 1024, "lens_nm": -18000, "stage_xy_um": [-0.66, -0.36], "mean": 36126.6, "contrast": 0.1518, "true_view_centre_minus_stage_reading_nm": [344, 287]}
  {"beamShift": 0.031, "defocus_nm": -11996.989, "size": 1024, "lens_nm": -12000, "stage_xy_um": [-0.66, -0.36], "mean": 35771.3, "contrast": 0.104, "true_view_centre_minus_stage_reading_nm": [342, 287]}
  {"beamShift": 0.031, "defocus_nm": -5996.999, "size": 1024, "lens_nm": -6000, "stage_xy_um": [-0.66, -0.36], "mean": 35403.4, "contrast": 0.0593, "true_view_centre_minus_stage_reading_nm": [340, 286]}
  {"beamShift": 0.031, "defocus_nm": 6002.968, "size": 1024, "lens_nm": 6000, "stage_xy_um": [-0.66, -0.36], "mean": 34720.7, "contrast": 0.054, "true_view_centre_minus_stage_reading_nm": [337, 286]}
  {"beamShift": 0.031, "defocus_nm": 12002.935, "size": 1024, "lens_nm": 12000, "stage_xy_um": [-0.66, -0.36], "mean": 34373.2, "contrast": 0.1114, "true_view_centre_minus_stage_reading_nm": [334, 286]}
  {"beamShift": 0.031, "defocus_nm": 18002.93, "size": 1024, "lens_nm": 18000, "stage_xy_um": [-0.66, -0.36], "mean": 34021.3, "contrast": 0.1671, "true_view_centre_minus_stage_reading_nm": [331, 286]}
  {"beamShift": 0.031, "defocus_nm": -2253.082, "size": 1024, "lens_nm": -2250, "stage_xy_um": [-0.66, -0.36], "mean": 35168.9, "contrast": 0.0254, "true_view_centre_minus_stage_reading_nm": [333, 287]}
  {"beamShift": 0.031, "defocus_nm": 3752.911, "size": 1024, "lens_nm": 3750, "stage_xy_um": [-0.66, -0.36], "mean": 34833.1, "contrast": 0.0366, "true_view_centre_minus_stage_reading_nm": [331, 287]}
  {"beamShift": 0.031, "defocus_nm": -15253.042, "size": 2048, "lens_nm": -15250, "stage_xy_um": [-0.66, -0.36], "mean": 18009.7, "contrast": 0.0517, "true_view_centre_minus_stage_reading_nm": [333, 288]}

--- seed 21 (pass): start {'beamShift': 0.03081746007315815, 'defocus_nm': 0.00453764858295345}
returned: {"positions_nm": [[-2001.7724445869312, 3068.9465472125867], [-1976.2743229019143, 3073.592745939083], [-1916.0494339042834, 2930.4986660511677], [-1983.0378991469142, 2149.917896370724], [-1912.791755675442, 2613.5857882716714], [-1995.4879663465385, 1382.204866048958], [-1891.4908435530383, 1944.9022486481738], [-1920.2122237651574, 1561.7898354429112], [-1822.8046183199808, 1568.650616267481], [-1626.6131822026514, 3104.7002793186607], [-1740.8926037281376, 1827.8983105326288], [-1847.1110538532298, 854.2261700985762], [-1859.775143207256, 808.653136586064], [-1867.4693395467134, 784.750001432822], [-2020.1178566450208, -1325.3402340294156], [-1889.810509325102, -552.2703332681156], [-184
parameters: {"size_nm": [20.0, 60.0], "aspect": [1.0, 1.6]}
true particles (the skill cannot see them): {"centre_nm": [980, 391], "true_count": 424, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[1112, 428, 27.2, 1.0], [909, 260, 40.4, 1.0], [1063, 243, 45.6, 1.0], [1171, 364, 37.3, 1.0], [1236, 398, 39.3, 1.0], [786, 606, 21.2, 1.0], [679, 537, 31.1, 1.0], [959, 58, 28.6, 1.0], [1289, 222, 32.0, 1.0], [1439, 361, 42.5, 1.0], [1168, -74, 21.7, 1.0], [964, -133, 42.8, 1.0], [1479, 27, 26.9, 1.0], [488, 780, 31.1, 1.0]], "found, with the step to the nearest true particle [x, y, dx, dy], best and worst": [[3779, 2855, 0, 0], [3049, 3177, 1, 0], [3590, 2514, 1, 0], [-1279, 1100, 1, 1], [-951, 141, 1, 1], [-853, -298, 1, 1], [-770, -1163, 1, 1], [-716, -1221, 1, 1], [3225, -1728, 106, -212], [268, 2648, 233, -48], [273, 2679, 228, -79], [635, 198, -159, -187], [-818, 3107, -183, -168], [-792, 3100, -208, -161]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": -0.003, "size": 1024, "lens_nm": 0, "stage_xy_um": [1.12, 0.42], "mean": 35062.3, "contrast": 0.0126, "true_view_centre_minus_stage_reading_nm": [-155, -40]}
  {"beamShift": 0.031, "defocus_nm": -16003.049, "size": 2048, "lens_nm": -16000, "stage_xy_um": [1.12, 0.42], "mean": 18013.7, "contrast": 0.0536, "true_view_centre_minus_stage_reading_nm": [-152, -39]}
  {"beamShift": 0.031, "defocus_nm": -18003.052, "size": 1024, "lens_nm": -18000, "stage_xy_um": [1.12, 0.42], "mean": 36051.3, "contrast": 0.1691, "true_view_centre_minus_stage_reading_nm": [-150, -38]}
  {"beamShift": 0.031, "defocus_nm": -11997.056, "size": 1024, "lens_nm": -12000, "stage_xy_um": [1.12, 0.42], "mean": 35704.9, "contrast": 0.1146, "true_view_centre_minus_stage_reading_nm": [-151, -38]}
  {"beamShift": 0.031, "defocus_nm": -5997.088, "size": 1024, "lens_nm": -6000, "stage_xy_um": [1.12, 0.42], "mean": 35361.7, "contrast": 0.0581, "true_view_centre_minus_stage_reading_nm": [-152, -38]}
  {"beamShift": 0.031, "defocus_nm": 6002.883, "size": 1024, "lens_nm": 6000, "stage_xy_um": [1.12, 0.42], "mean": 34677.1, "contrast": 0.0519, "true_view_centre_minus_stage_reading_nm": [-154, -39]}
  {"beamShift": 0.031, "defocus_nm": 12002.89, "size": 1024, "lens_nm": 12000, "stage_xy_um": [1.12, 0.42], "mean": 34329.4, "contrast": 0.1025, "true_view_centre_minus_stage_reading_nm": [-155, -39]}
  {"beamShift": 0.031, "defocus_nm": 18002.896, "size": 1024, "lens_nm": 18000, "stage_xy_um": [1.12, 0.42], "mean": 33986.6, "contrast": 0.1602, "true_view_centre_minus_stage_reading_nm": [-156, -39]}
  {"beamShift": 0.031, "defocus_nm": -2753.11, "size": 1024, "lens_nm": -2750, "stage_xy_um": [1.12, 0.42], "mean": 35164.0, "contrast": 0.0294, "true_view_centre_minus_stage_reading_nm": [-152, -38]}
  {"beamShift": 0.031, "defocus_nm": 3252.877, "size": 1024, "lens_nm": 3250, "stage_xy_um": [1.12, 0.42], "mean": 34820.4, "contrast": 0.0313, "true_view_centre_minus_stage_reading_nm": [-154, -38]}
  {"beamShift": 0.031, "defocus_nm": -15753.097, "size": 2048, "lens_nm": -15750, "stage_xy_um": [1.12, 0.42], "mean": 18000.7, "contrast": 0.0529, "true_view_centre_minus_stage_reading_nm": [-151, -37]}

Find the cause of the failures in the evidence, then write the repaired complete file.

# Budget
Replies left, including this one: 1. Experiments you may still run: 0. Reply with the complete skill in a ```python block.