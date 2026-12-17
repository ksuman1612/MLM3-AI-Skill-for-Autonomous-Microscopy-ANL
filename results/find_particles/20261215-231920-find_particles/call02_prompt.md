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

# Your latest version (v01)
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
    "description": "Finds focus from a through-focus contrast series, takes one underfocused overview "
                   "and selects particles by equivalent diameter and aspect ratio.",
    "parameters": {"size_nm": "[min, max]", "aspect": "[min, max]"},
}

MAG = 8300.0
C2 = 0.70
UNDERFOCUS_UM = 16.0
ANGLE_DEG = 276.5
HALF_BOX_NM = 3000.0
STEP_UM = 6.0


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
        im, px = grab(m, 1024, 0.5)
        even, level = evenness(im)
        c2 = C2
        if even < 0.5:
            tried = [(even, C2, im)]
            for trial in (0.76, 0.82, 0.64, 0.90):
                m.optics.intensity = trial
                im2, px = grab(m, 1024, 0.5)
                e2, l2 = evenness(im2)
                if l2 > 5:
                    tried.append((e2, trial, im2))
                if e2 >= 0.6 and l2 > 5:
                    break
            even, c2, im = max(tried, key=lambda q: q[0])
            m.optics.intensity = c2
            level = evenness(im)[1]
        info.update(intensity=c2, evenness=round(even, 3), level=round(level, 1))

        # Focus: centre of the well of fine contrast against defocus.
        scan = {0.0: contrast(im)}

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
        focus_ok = (centre is not None and r2 > 0.75 and rise > 1.15
                    and ds[0] + 3 < centre < ds[-1] - 3)
        if centre is None:
            centre = float(ds[int(np.argmin(vs))])
        info.update(focus_rel_um=round(centre, 2), focus_fit_r2=round(r2, 3),
                    focus_rise=round(rise, 3),
                    focus_scan=[[d, float("%.4g" % scan[d])] for d in ds])

        # The measuring image.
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
        u = (col - cc) * px
        v = -(row - cr) * px
        dx = u * ct + v * st
        dy = -u * st + v * ct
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
## Train seeds
pass rate 0.40, mean time 41.7 s, score 0.351
seed 1: FAIL, 44.5 s, 10 images, check {"true": 210, "found": 264, "matched": 115, "f1": 0.48523206751054854, "stage_error_removed_nm": [60, -246]}
seed 2: pass, 38.2 s, 10 images, check {"true": 430, "found": 422, "matched": 298, "f1": 0.6995305164319248, "stage_error_removed_nm": [240, 289]}
seed 3: FAIL, 39.6 s, 10 images, check {"true": 224, "found": 319, "matched": 55, "f1": 0.2025782688766114, "stage_error_removed_nm": [422, 363]}
seed 4: pass, 42.0 s, 10 images, check {"true": 157, "found": 128, "matched": 112, "f1": 0.7859649122807018, "stage_error_removed_nm": [-396, 246]}
seed 5: FAIL, 44.2 s, 10 images, check {"true": 444, "found": 420, "matched": 211, "f1": 0.48842592592592593, "stage_error_removed_nm": [-436, -19]}

--- seed 1 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 0.02172060670553327}
returned: {"positions_nm": [[-2792.625413526157, 4101.12538512754], [-2783.446720337067, 3645.6059190631104], [-2843.150604672363, 2590.802960051802], [-2636.318651649157, 4256.360457325143], [-2648.3318849483485, 3510.549784233822], [-2754.3601168477576, 2345.3197899165816], [-2854.35463724445, 1184.9990561112613], [-2580.859194857039, 3528.8286810697427], [-2670.946338901336, 2636.6647147690555], [-2792.015161324134, 1582.069560017586], [-2605.563581815269, 2766.3810257325586], [-2826.7262457947845, 689.1976153984034], [-2514.8453097644865, 3590.3455991322035], [-2422.5206778534857, 4168.17984975762], [-2388.258977311838, 4454.632658840957], [-2765.936394152844, 936.0592138673896], [-2681.7959795449
parameters: {"size_nm": [10.0, 30.0], "aspect": [3.0, 50.0]}
true particles (the skill cannot see them): {"centre_nm": [107, 1556], "true_count": 210, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[188, 1632, 29.4, 5.0], [313, 1613, 19.1, 5.0], [238, 1876, 18.9, 5.0], [-246, 1463, 27.9, 5.0], [217, 1916, 24.1, 5.0], [-146, 1910, 29.0, 5.0], [-367, 1355, 27.8, 5.0], [442, 1963, 25.4, 5.0], [-414, 1808, 27.1, 5.0], [740, 1777, 17.7, 5.0], [-511, 1850, 24.4, 5.0], [-412, 1098, 19.1, 5.0], [-23, 2266, 24.5, 5.0], [-301, 950, 29.7, 5.0]], "found, with the step to the nearest true particle [x, y, dx, dy], best and worst": [[-490, -979, 0, 0], [-175, -1223, 0, 2], [-943, -1051, 1, -2], [-983, -1410, 2, -1], [-759, -535, -1, -2], [284, -920, -1, 2], [-1276, -1234, 2, -2], [-962, -697, 0, -3], [200, 4515, -388, -13], [-2101, 3865, -336, 288], [-2434, 321, 288, 345], [-2411, 300, 265, 365], [-2067, 3892, 292, -344], [-2440, 282, 294, 384]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 0.012, "size": 1024, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 35020.7, "contrast": 0.0126, "true_view_centre_minus_stage_reading_nm": [50, -254]}
  {"beamShift": 0.031, "defocus_nm": -18002.986, "size": 1024, "lens_nm": -18000, "stage_xy_um": [0.05, 1.8], "mean": 36073.7, "contrast": 0.1594, "true_view_centre_minus_stage_reading_nm": [52, -251]}
  {"beamShift": 0.031, "defocus_nm": -11996.996, "size": 1024, "lens_nm": -12000, "stage_xy_um": [0.05, 1.8], "mean": 35715.5, "contrast": 0.104, "true_view_centre_minus_stage_reading_nm": [51, -251]}
  {"beamShift": 0.031, "defocus_nm": -5996.969, "size": 1024, "lens_nm": -6000, "stage_xy_um": [0.05, 1.8], "mean": 35359.9, "contrast": 0.0552, "true_view_centre_minus_stage_reading_nm": [50, -251]}
  {"beamShift": 0.031, "defocus_nm": 6003.005, "size": 1024, "lens_nm": 6000, "stage_xy_um": [0.05, 1.8], "mean": 34641.7, "contrast": 0.0591, "true_view_centre_minus_stage_reading_nm": [48, -251]}
  {"beamShift": 0.031, "defocus_nm": 12002.981, "size": 1024, "lens_nm": 12000, "stage_xy_um": [0.05, 1.8], "mean": 34289.4, "contrast": 0.1175, "true_view_centre_minus_stage_reading_nm": [46, -251]}
  {"beamShift": 0.031, "defocus_nm": 18002.996, "size": 1024, "lens_nm": 18000, "stage_xy_um": [0.05, 1.8], "mean": 33958.3, "contrast": 0.169, "true_view_centre_minus_stage_reading_nm": [45, -250]}
  {"beamShift": 0.031, "defocus_nm": -2253.013, "size": 1024, "lens_nm": -2250, "stage_xy_um": [0.05, 1.8], "mean": 35082.8, "contrast": 0.0265, "true_view_centre_minus_stage_reading_nm": [48, -249]}
  {"beamShift": 0.031, "defocus_nm": 3752.978, "size": 1024, "lens_nm": 3750, "stage_xy_um": [0.05, 1.8], "mean": 34727.6, "contrast": 0.0404, "true_view_centre_minus_stage_reading_nm": [47, -249]}
  {"beamShift": 0.031, "defocus_nm": -15252.998, "size": 2048, "lens_nm": -15250, "stage_xy_um": [0.05, 1.8], "mean": 17977.1, "contrast": 0.0518, "true_view_centre_minus_stage_reading_nm": [50, -247]}

--- seed 3 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 3.0117307412316348}
returned: {"positions_nm": [[-4060.0666279330126, 2256.015901895139], [-4143.358742610022, 1552.0191705573866], [-4218.026753043613, 408.5134455407198], [-4124.95055027325, 872.0735127495356], [-4044.698723455729, 1469.9262294198616], [-4140.168141975858, 236.4122006671165], [-3981.956440689394, 481.043084602598], [-4183.1978324944475, -1583.322363590862], [-4201.655124930696, -1849.0854490387187], [-3917.9641217349163, 514.6100294694155], [-3976.464515839103, -91.10007860278608], [-3640.4384438171755, 2173.23463625816], [-4234.3444264205245, -3129.075284370427], [-4067.4762624893456, -2087.804081221655], [-4085.785896159893, -2429.8710935944796], [-3967.82835324769, -1533.2047688593734], [-3922.78109
parameters: {"size_nm": [10.0, 30.0], "aspect": [3.0, 50.0]}
true particles (the skill cannot see them): {"centre_nm": [-1235, -689], "true_count": 224, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[-1187, -829, 23.9, 5.0], [-1421, -558, 24.6, 5.0], [-1505, -704, 15.5, 5.0], [-962, -700, 29.4, 5.0], [-1149, -968, 25.4, 5.0], [-1543, -408, 26.0, 5.0], [-942, -1053, 20.3, 5.0], [-868, -1019, 28.1, 5.0], [-761, -537, 28.8, 5.0], [-1691, -472, 23.6, 5.0], [-1274, -1236, 24.8, 5.0], [-1042, -135, 22.2, 5.0], [-1496, -1218, 17.4, 5.0], [-1300, -87, 20.7, 5.0]], "found, with the step to the nearest true particle [x, y, dx, dy], best and worst": [[-718, -3604, -4, 3], [-2170, -3665, -4, -4], [-1938, -3645, -6, -3], [-861, -3453, -7, -1], [-1137, -3291, -7, -2], [-3462, -3480, -3, -7], [-3247, -3580, -3, -7], [-4040, -3676, 1, -8], [-996, 1769, -461, -144], [-1736, 2026, 279, -401], [-1827, 2093, -488, -65], [-716, 2307, 205, -457], [-1804, 2075, -511, -47], [-1775, 2053, 318, -428]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 3.017, "size": 1024, "lens_nm": 0, "stage_xy_um": [-1.66, -1.05], "mean": 34974.9, "contrast": 0.0126, "true_view_centre_minus_stage_reading_nm": [412, 356]}
  {"beamShift": 0.031, "defocus_nm": -18002.948, "size": 1024, "lens_nm": -18000, "stage_xy_um": [-1.66, -1.05], "mean": 36021.5, "contrast": 0.1646, "true_view_centre_minus_stage_reading_nm": [414, 357]}
  {"beamShift": 0.031, "defocus_nm": -11996.96, "size": 1024, "lens_nm": -12000, "stage_xy_um": [-1.66, -1.05], "mean": 35643.5, "contrast": 0.1182, "true_view_centre_minus_stage_reading_nm": [411, 357]}
  {"beamShift": 0.031, "defocus_nm": -5996.965, "size": 1024, "lens_nm": -6000, "stage_xy_um": [-1.66, -1.05], "mean": 35316.7, "contrast": 0.0584, "true_view_centre_minus_stage_reading_nm": [409, 357]}
  {"beamShift": 0.031, "defocus_nm": 6003.026, "size": 1024, "lens_nm": 6000, "stage_xy_um": [-1.66, -1.05], "mean": 34628.1, "contrast": 0.0568, "true_view_centre_minus_stage_reading_nm": [406, 356]}
  {"beamShift": 0.031, "defocus_nm": 12003.009, "size": 1024, "lens_nm": 12000, "stage_xy_um": [-1.66, -1.05], "mean": 34271.1, "contrast": 0.1168, "true_view_centre_minus_stage_reading_nm": [404, 356]}
  {"beamShift": 0.031, "defocus_nm": 18003.015, "size": 1024, "lens_nm": 18000, "stage_xy_um": [-1.66, -1.05], "mean": 33956.0, "contrast": 0.1597, "true_view_centre_minus_stage_reading_nm": [402, 356]}
  {"beamShift": 0.031, "defocus_nm": -2752.984, "size": 1024, "lens_nm": -2750, "stage_xy_um": [-1.66, -1.05], "mean": 35111.0, "contrast": 0.0311, "true_view_centre_minus_stage_reading_nm": [404, 357]}
  {"beamShift": 0.031, "defocus_nm": 3253.015, "size": 1024, "lens_nm": 3250, "stage_xy_um": [-1.66, -1.05], "mean": 34785.2, "contrast": 0.0331, "true_view_centre_minus_stage_reading_nm": [402, 357]}
  {"beamShift": 0.031, "defocus_nm": -15752.985, "size": 2048, "lens_nm": -15750, "stage_xy_um": [-1.66, -1.05], "mean": 17989.0, "contrast": 0.053, "true_view_centre_minus_stage_reading_nm": [404, 358]}

--- seed 5 (FAIL): start {'beamShift': 0.03081746007315815, 'defocus_nm': 3.10348167936496}
returned: {"positions_nm": [[-2181.6284816892935, 3827.409842294721], [-2132.3872427058805, 4087.8908864969094], [-2161.5945965729543, 3744.6319422552606], [-2156.4506076923662, 3141.014445101478], [-2077.87387066804, 3536.006521859845], [-2109.539263701025, 3033.632975224366], [-2053.380285341588, 3481.907369311616], [-2108.297552320681, 1796.696961269007], [-1872.0459099494692, 3769.6928029599767], [-1888.6512580850726, 2941.601921280872], [-1959.023631286148, 2160.9094114210316], [-1886.368069835597, 2623.2984480810223], [-2180.1723361812547, -336.9236101865765], [-1711.440908125965, 3707.7212332559857], [-1898.6039272231446, 1572.1157164910992], [-1596.393349543791, 4158.2789353442895], [-2084.106
parameters: {"size_nm": [20.0, 60.0], "aspect": [1.0, 1.6]}
true particles (the skill cannot see them): {"centre_nm": [796, 1213], "true_count": 444, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[625, 1522, 35.9, 1.0], [314, 1114, 36.2, 1.0], [340, 1019, 59.0, 1.0], [319, 1350, 25.8, 1.0], [488, 780, 31.1, 1.0], [240, 1203, 29.8, 1.0], [210, 1062, 31.6, 1.0], [786, 606, 21.2, 1.0], [739, 1858, 34.6, 1.0], [194, 890, 37.4, 1.0], [679, 537, 31.1, 1.0], [275, 1742, 43.6, 1.0], [24, 1238, 34.9, 1.0], [102, 840, 30.1, 1.0]], "found, with the step to the nearest true particle [x, y, dx, dy], best and worst": [[-1494, -1778, -2, 0], [-1962, -1649, -2, -2], [-1657, -1591, -4, -1], [-633, -1745, -6, 1], [-729, -1422, -7, 0], [-642, -1416, -7, 0], [-182, -1765, -7, 2], [-604, -1310, -8, 0], [678, 285, 231, -25], [669, 255, 240, 5], [945, 2756, -227, -98], [660, 226, 249, 34], [652, 196, -176, -185], [-766, 3108, -234, -169]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 3.091, "size": 1024, "lens_nm": 0, "stage_xy_um": [1.23, 1.23], "mean": 34960.1, "contrast": 0.0126, "true_view_centre_minus_stage_reading_nm": [-447, -26]}
  {"beamShift": 0.031, "defocus_nm": -18002.904, "size": 1024, "lens_nm": -18000, "stage_xy_um": [1.23, 1.23], "mean": 36045.5, "contrast": 0.159, "true_view_centre_minus_stage_reading_nm": [-446, -24]}
  {"beamShift": 0.031, "defocus_nm": -11996.898, "size": 1024, "lens_nm": -12000, "stage_xy_um": [1.23, 1.23], "mean": 35680.2, "contrast": 0.1126, "true_view_centre_minus_stage_reading_nm": [-448, -23]}
  {"beamShift": 0.031, "defocus_nm": -5996.898, "size": 1024, "lens_nm": -6000, "stage_xy_um": [1.23, 1.23], "mean": 35338.6, "contrast": 0.0555, "true_view_centre_minus_stage_reading_nm": [-450, -22]}
  {"beamShift": 0.031, "defocus_nm": 6003.11, "size": 1024, "lens_nm": 6000, "stage_xy_um": [1.23, 1.23], "mean": 34625.7, "contrast": 0.0601, "true_view_centre_minus_stage_reading_nm": [-454, -22]}
  {"beamShift": 0.031, "defocus_nm": 12003.086, "size": 1024, "lens_nm": 12000, "stage_xy_um": [1.23, 1.23], "mean": 34288.4, "contrast": 0.1161, "true_view_centre_minus_stage_reading_nm": [-456, -22]}
  {"beamShift": 0.031, "defocus_nm": 18003.091, "size": 1024, "lens_nm": 18000, "stage_xy_um": [1.23, 1.23], "mean": 33963.1, "contrast": 0.1682, "true_view_centre_minus_stage_reading_nm": [-458, -21]}
  {"beamShift": 0.031, "defocus_nm": -2502.899, "size": 1024, "lens_nm": -2500, "stage_xy_um": [1.23, 1.23], "mean": 35126.0, "contrast": 0.0276, "true_view_centre_minus_stage_reading_nm": [-456, -19]}
  {"beamShift": 0.031, "defocus_nm": 3503.085, "size": 1024, "lens_nm": 3500, "stage_xy_um": [1.23, 1.23], "mean": 34781.9, "contrast": 0.0337, "true_view_centre_minus_stage_reading_nm": [-458, -19]}
  {"beamShift": 0.031, "defocus_nm": -15502.912, "size": 2048, "lens_nm": -15500, "stage_xy_um": [1.23, 1.23], "mean": 17984.3, "contrast": 0.0522, "true_view_centre_minus_stage_reading_nm": [-456, -17]}

--- seed 2 (pass): start {'beamShift': 0.03081746007315815, 'defocus_nm': 2.9991436506533136}
returned: {"positions_nm": [[-3564.256582113053, 2014.557746125285], [-3667.652747103407, 1086.080933046115], [-3477.4852792403262, 1993.0869258666864], [-3658.768373341022, 289.7505667214371], [-3533.156991709936, 920.8635389313702], [-3528.5678804596746, 975.7990676229829], [-3578.8529354232032, 467.5874939594922], [-3478.0869805448065, 1193.6592119692361], [-3593.243901513313, 158.22440289807088], [-3382.538857217787, 1957.5693619589213], [-3389.632355276646, 1643.9345729233416], [-3529.644372745308, 425.6668358723578], [-3568.6564287854108, 38.64350556691494], [-3682.8162971285983, -1022.9007740161476], [-3711.228799633036, -1792.3944683103375], [-3245.426173615486, 2067.912762048366], [-3571.0670
parameters: {"size_nm": [20.0, 60.0], "aspect": [1.0, 1.6]}
true particles (the skill cannot see them): {"centre_nm": [-714, -507], "true_count": 430, "nearest_to_centre [x, y, equivalent diameter, aspect]": [[-787, -624, 33.0, 1.0], [-643, -666, 36.0, 1.0], [-634, -343, 41.6, 1.0], [-546, -374, 36.4, 1.0], [-852, -296, 39.5, 1.0], [-429, -620, 57.4, 1.0], [-549, -782, 37.4, 1.0], [-672, -159, 50.1, 1.0], [-316, -228, 37.5, 1.0], [-255, -327, 29.9, 1.0], [-319, -823, 30.3, 1.0], [-230, -140, 31.8, 1.0], [-657, 105, 40.4, 1.0], [-1170, -93, 59.4, 1.0]], "found, with the step to the nearest true particle [x, y, dx, dy], best and worst": [[184, -3456, -3, 0], [-633, -3481, -2, -3], [30, -3134, -4, -1], [172, -3127, -4, -1], [344, -3450, -4, 1], [-1031, -3457, -2, -4], [474, -3494, -4, 2], [-240, -2909, -4, -3], [-3079, 1832, 123, 220], [653, 201, -177, -189], [-2966, 1770, 10, 283], [-2577, -1363, -295, 50], [-3711, -1792, 254, -169], [-2946, 1746, -10, 306]]}
images in order (true values from the twin, which the skill cannot see):
  {"beamShift": 0.031, "defocus_nm": 3.008, "size": 1024, "lens_nm": 0, "stage_xy_um": [-0.95, -0.8], "mean": 34978.6, "contrast": 0.0125, "true_view_centre_minus_stage_reading_nm": [230, 282]}
  {"beamShift": 0.031, "defocus_nm": -18002.991, "size": 1024, "lens_nm": -18000, "stage_xy_um": [-0.95, -0.8], "mean": 36001.2, "contrast": 0.1725, "true_view_centre_minus_stage_reading_nm": [232, 282]}
  {"beamShift": 0.031, "defocus_nm": -11996.967, "size": 1024, "lens_nm": -12000, "stage_xy_um": [-0.95, -0.8], "mean": 35645.8, "contrast": 0.1176, "true_view_centre_minus_stage_reading_nm": [230, 282]}
  {"beamShift": 0.031, "defocus_nm": -5996.99, "size": 1024, "lens_nm": -6000, "stage_xy_um": [-0.95, -0.8], "mean": 35308.8, "contrast": 0.0577, "true_view_centre_minus_stage_reading_nm": [229, 281]}
  {"beamShift": 0.031, "defocus_nm": 6003.003, "size": 1024, "lens_nm": 6000, "stage_xy_um": [-0.95, -0.8], "mean": 34618.3, "contrast": 0.0552, "true_view_centre_minus_stage_reading_nm": [226, 280]}
  {"beamShift": 0.031, "defocus_nm": 12003.029, "size": 1024, "lens_nm": 12000, "stage_xy_um": [-0.95, -0.8], "mean": 34266.4, "contrast": 0.1146, "true_view_centre_minus_stage_reading_nm": [225, 280]}
  {"beamShift": 0.031, "defocus_nm": 18002.999, "size": 1024, "lens_nm": 18000, "stage_xy_um": [-0.95, -0.8], "mean": 33933.4, "contrast": 0.1677, "true_view_centre_minus_stage_reading_nm": [223, 280]}
  {"beamShift": 0.031, "defocus_nm": -2753.017, "size": 1024, "lens_nm": -2750, "stage_xy_um": [-0.95, -0.8], "mean": 35123.6, "contrast": 0.0293, "true_view_centre_minus_stage_reading_nm": [226, 281]}
  {"beamShift": 0.031, "defocus_nm": 3253.011, "size": 1024, "lens_nm": 3250, "stage_xy_um": [-0.95, -0.8], "mean": 34754.0, "contrast": 0.0336, "true_view_centre_minus_stage_reading_nm": [224, 281]}
  {"beamShift": 0.031, "defocus_nm": -15753.015, "size": 2048, "lens_nm": -15750, "stage_xy_um": [-0.95, -0.8], "mean": 17975.5, "contrast": 0.0527, "true_view_centre_minus_stage_reading_nm": [227, 282]}

Find the cause of the failures in the evidence, then write the repaired complete file.

# Budget
Replies left, including this one: 2. Experiments you may still run: 0. Reply with the complete skill in a ```python block.