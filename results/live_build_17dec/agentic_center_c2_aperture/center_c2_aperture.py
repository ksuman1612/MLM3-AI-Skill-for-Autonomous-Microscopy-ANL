"""Centre the C2 aperture by nulling the walk of the beam disc through crossover.

The lit disc on the camera is the C2 aperture projected through the condenser. With the aperture off axis, the disc
centre moves when C2 (intensity) goes from one side of crossover to the other; with it centred, the disc grows and
shrinks about a fixed point. The skill
  1. sweeps C2 and picks one setting on each side of crossover where the whole disc is inside the field,
  2. measures the walk (disc centre above minus below crossover) at the start and after two known aperture moves,
     which gives the 2x2 response of the walk to the aperture position,
  3. solves for zero walk, moves there, measures again and repeats until the remaining error is small."""
import numpy as np
from scipy import ndimage
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point

SKILL = {"name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
         "description": "Centre the C2 aperture by nulling the beam-disc walk through C2 crossover.",
         "parameters": {
             "size_px": {"default": 512, "min": 512, "max": 1024, "faster": "lower"},
             "exposure_s": {"default": 0.1, "min": 0.02, "max": 0.5, "faster": "lower"},
             "sweep_half": {"default": 0.08, "min": 0.04, "max": 0.2, "faster": "lower"},
             "sweep_steps": {"default": 9, "min": 5, "max": 25, "faster": "lower"},
             "target_radius_frac": {"default": 0.27, "min": 0.1, "max": 0.4},
             "undershoot": {"default": 0.04, "min": 0.01, "max": 0.1},
             "cal_step_um": {"default": 8.0, "min": 2.0, "max": 20.0},
             "tol_um": {"default": 0.1, "min": 0.02, "max": 1.0, "faster": "higher"},
             "max_iter": {"default": 5, "min": 1, "max": 10, "faster": "lower"}}}


# ---------------------------------------------------------------- acquisition
def acquire(m, intensity, p):
    """Frame at one C2 setting."""
    m.optics.intensity = float(intensity)
    img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, int(p["size_px"]), float(p["exposure_s"]))
    return np.asarray(img.data, dtype=float)


def set_aperture(m, xy):
    m.optics.aperture_mechanisms.C2.position = Point(x=float(xy[0]), y=float(xy[1]))


# ---------------------------------------------------------------- analysis
def analyse_disc(im):
    """Centre (x, y) and equivalent radius in px of a beam disc that lies wholly in the field, else None."""
    h, w = im.shape
    smooth = ndimage.uniform_filter(im, 3)
    border = np.concatenate([smooth[:3].ravel(), smooth[-3:].ravel(), smooth[:, :3].ravel(), smooth[:, -3:].ravel()])
    top = np.percentile(smooth, 99.9)
    if top < 50 or np.max(border) > 0.2 * top:              # nothing lit, or the beam reaches the edge
        return None
    level = np.median(smooth[smooth > 0.5 * top])
    lab, n = ndimage.label(smooth > 0.5 * level)
    if n == 0:
        return None
    k = 1 + int(np.argmax(ndimage.sum_labels(np.ones_like(im), lab, np.arange(1, n + 1))))
    mask = ndimage.binary_fill_holes(lab == k)
    area = float(mask.sum())
    if area < 30:
        return None
    # soft edge: count edge pixels by their fraction of the plateau, so the centre is sub-pixel
    near = ndimage.binary_dilation(mask, iterations=4)
    core = ndimage.binary_erosion(mask, iterations=4)
    weight = np.where(core, 1.0, np.where(near, np.clip(smooth / level, 0.0, 1.0), 0.0))
    yy, xx = np.mgrid[:h, :w]
    s = weight.sum()
    return (float((weight * xx).sum() / s), float((weight * yy).sum() / s), float(np.sqrt(area / np.pi)))


def analyse_sweep(settings, discs, target):
    """One C2 setting on each side of crossover with a disc near the target radius (px), or None."""
    ok = [(s, d[2]) for s, d in zip(settings, discs) if d is not None]
    if len(ok) < 3:
        return None
    ok = np.array(sorted(ok))
    i = int(np.argmin(ok[:, 1]))
    lo, hi = ok[:i + 1], ok[i:]
    if len(lo) < 2 or len(hi) < 2:
        return None
    pick = lambda side: float(side[np.argmin(np.abs(side[:, 1] - target)), 0])
    a, b = pick(lo), pick(hi)
    return (a, b) if a < b else None


# ---------------------------------------------------------------- measurement steps
def find_settings(m, p):
    """Sweep C2 about the start setting, finer and then wider, until discs on both sides of crossover are seen."""
    start = float(m.optics.intensity)
    target = p["target_radius_frac"] * p["size_px"]
    for widen, dens in ((1, 1), (2, 3), (4, 6)):
        half = p["sweep_half"] * widen
        zs = np.linspace(max(start - half, 0.0), min(start + half, 1.0), int(p["sweep_steps"]) * dens)
        discs = [analyse_disc(acquire(m, z, p)) for z in zs]
        pair = analyse_sweep(zs, discs, target)
        if pair:
            return pair
    raise RuntimeError("no pair of C2 settings with the whole beam disc in view on both sides of crossover")


def measure_walk(m, pair, p):
    """Disc centre above crossover minus below it, px.

    The disc centre has C2 hysteresis: it differs between the rising and the falling branch. The undershoot puts both
    settings on the rising branch; otherwise the jump between branches would be read as aperture misalignment."""
    m.optics.intensity = max(float(pair[0]) - float(p["undershoot"]), 0.0)
    discs = [analyse_disc(acquire(m, s, p)) for s in pair]
    if any(d is None for d in discs):
        return None
    return np.array([discs[1][0] - discs[0][0], discs[1][1] - discs[0][1]])


def calibrate(m, pair, pos, walk, p):
    """2x2 response d(walk px)/d(aperture m) from one known move along each axis."""
    cols = []
    for axis in range(2):
        for step in (p["cal_step_um"], -p["cal_step_um"], p["cal_step_um"] / 3, -p["cal_step_um"] / 3):
            trial = pos.copy()
            trial[axis] += step * 1e-6
            set_aperture(m, trial)
            w = measure_walk(m, pair, p)
            if w is not None:
                cols.append((w - walk) / (step * 1e-6))
                break
        else:
            raise RuntimeError("the beam disc left the field during the aperture calibration")
    resp = np.array(cols).T
    if np.linalg.cond(resp) > 20:
        raise RuntimeError("the beam walk does not respond to the aperture in two directions")
    return resp


def run(microscope, **params):
    m = microscope
    p = {k: v["default"] for k, v in SKILL["parameters"].items()}
    p.update(params)
    start_intensity = float(m.optics.intensity)
    here = m.optics.aperture_mechanisms.C2.position
    start = np.array([here.x, here.y], dtype=float)
    pos, history = start.copy(), []
    converged = False
    try:
        pair = find_settings(m, p)
        walk = measure_walk(m, pair, p)
        if walk is None:
            raise RuntimeError("the beam disc is not measurable at the chosen C2 settings")
        resp = calibrate(m, pair, pos, walk, p)
        for _ in range(int(p["max_iter"])):
            pos = pos - np.linalg.solve(resp, walk)
            set_aperture(m, pos)
            new = measure_walk(m, pair, p)
            if new is None:
                raise RuntimeError("the beam disc left the field after the aperture correction")
            walk = new
            err_um = float(np.hypot(*np.linalg.solve(resp, walk)) * 1e6)
            history.append(err_um)
            if err_um < p["tol_um"]:
                converged = True
                break
    finally:
        m.optics.intensity = start_intensity
    return {"converged": converged, "c2_settings": list(pair), "start_position_m": start.tolist(),
            "position_m": pos.tolist(), "residual_um": history, "walk_px": walk.tolist(),
            "response_px_per_um": (resp * 1e-6).tolist()}
