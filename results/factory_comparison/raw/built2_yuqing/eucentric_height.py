"""Eucentric height by the stage-tilt image shift (Au on holey carbon, ~100 kx).

Away from eucentric height h, tilting the stage by alpha moves the image sideways by h * sin(alpha). Each
measurement is an image pair (tilt 0 -> +alpha -> back to 0), registered by phase correlation of high-passed,
hot-pixel-clipped, beam-edge-masked frames. The shift direction, scale and sign (image px per um of stage z) are
calibrated in the run with a known z step at a small tilt (shift stays well inside the field, no wrap-around);
then z is corrected and re-measured with a larger tilt until the predicted correction is small. A pair with a weak
correlation peak (hole / empty field) triggers a sideways stage move."""
import math
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {
    "name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
    "description": "Set stage Z to the eucentric height from the image shift between stage tilts (0, +alpha); "
                   "scale and sign calibrated with a known z step, then iterative z correction.",
    "parameters": {
        "frame_px": {"default": 512, "min": 512, "max": 1024, "faster": "lower"},
        "exposure_s": {"default": 0.1, "min": 0.02, "max": 0.5, "faster": "lower"},
        "tilt0_deg": {"default": 0.5, "min": 0.2, "max": 1.0},
        "tilt_fine_deg": {"default": 2.0, "min": 0.5, "max": 5.0},
        "cal_dz_um": {"default": 3.0, "min": 1.0, "max": 8.0},
        "max_shift_frac": {"default": 0.4, "min": 0.2, "max": 0.45},
        "pnr_min": {"default": 12.0, "min": 5.0, "max": 40.0},
        "hp_sigma_px": {"default": 6.0, "min": 2.0, "max": 20.0},
        "erode_px": {"default": 12, "min": 2, "max": 40},
        "relocate_um": {"default": 1.5, "min": 0.5, "max": 5.0},
        "max_relocate": {"default": 6, "min": 1, "max": 12},
        "done_um": {"default": 0.1, "min": 0.03, "max": 0.3, "faster": "higher"},
        "max_iter": {"default": 6, "min": 2, "max": 10, "faster": "lower"},
        "max_step_um": {"default": 20.0, "min": 10.0, "max": 60.0},
        "defocus_offset_um": {"default": -4.0, "min": -10.0, "max": 10.0},
    },
}


# ----------------------------------------------------------------------------------------------- acquisition
def acquire(m, p):
    img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, int(p["frame_px"]), float(p["exposure_s"]))
    return np.asarray(img.data, dtype=float), float(img.metadata.binary_result.pixel_size.x)


def acquire_tilt_pair(m, p, alpha):
    """Frames at tilt ~0 and ~+alpha; returns to tilt 0. The stage lands short of the target after reversals
    (backlash), so the tilts actually reached are read back and returned."""
    st = m.specimen.stage
    ta = float(st.position.a or 0.0)
    a, px = acquire(m, p)
    st.absolute_move(StagePosition(a=float(alpha)))
    tb = float(st.position.a or 0.0)
    b, _ = acquire(m, p)
    st.absolute_move(StagePosition(a=0.0))
    return a, b, px, math.sin(tb) - math.sin(ta)


# ----------------------------------------------------------------------------------------------- analysis
def analyse_prep(im, p):
    """High-passed frame, hot pixels clipped, unlit area (beam edge) masked with a soft edge; plus lit fraction."""
    im = im.astype(float)
    lit = im > 0.3 * np.percentile(im, 90)
    lit = ndi.binary_erosion(lit, iterations=int(p["erode_px"]))
    if lit.sum() < 0.05 * im.size:
        return None, float(lit.mean())
    im = np.minimum(im, np.percentile(im[lit], 99.9))
    hp = im - ndi.gaussian_filter(im, float(p["hp_sigma_px"]))
    hp = ndi.gaussian_filter(hp, 1.0) * ndi.gaussian_filter(lit.astype(float), 4)
    return hp / max(float(hp.std()), 1e-9), float(lit.mean())


def analyse_shift(a, b, p):
    """Shift (dy, dx) in px of b relative to a by phase correlation, limited to max_shift_frac of the field;
    returns (dy, dx, peak-to-noise ratio)."""
    n0, n1 = a.shape
    A = np.fft.fft2(a); B = np.fft.fft2(b)
    F = np.conj(A) * B
    F = F / (np.abs(F) + 1e-3 * np.abs(F).max())
    c = np.fft.fftshift(np.fft.ifft2(F).real)
    yy, xx = np.indices(c.shape)
    lim = p["max_shift_frac"] * n0
    cm = np.where(np.hypot(yy - n0 // 2, xx - n1 // 2) <= lim, c, -np.inf)
    i, j = np.unravel_index(int(np.argmax(cm)), c.shape)

    def sub(m1, c0, p1):
        den = m1 - 2 * c0 + p1
        return 0.5 * (m1 - p1) / den if den < 0 else 0.0
    di = sub(c[i - 1, j], c[i, j], c[(i + 1) % n0, j])
    dj = sub(c[i, j - 1], c[i, j], c[i, (j + 1) % n1])
    pnr = (c[i, j] - np.median(c)) / max(float(c.std()), 1e-12)
    return float(i - n0 // 2 + di), float(j - n1 // 2 + dj), float(pnr)


# ----------------------------------------------------------------------------------------------- procedures
def measure(m, p, alpha, log):
    """Tilt-pair image shift divided by sin(alpha), in nm, as a (y, x) vector in image coordinates. A weak
    correlation (hole, empty or dark field) triggers a sideways stage move and a retry."""
    st = m.specimen.stage
    for k in range(int(p["max_relocate"]) + 1):
        a, b, px, ds = acquire_tilt_pair(m, p, alpha)
        pa, la = analyse_prep(a, p)
        pb, lb = analyse_prep(b, p)
        if pa is not None and pb is not None:
            dy, dx, pnr = analyse_shift(pa, pb, p)
            log["meas"].append({"alpha_deg": round(math.degrees(alpha), 3), "z_um": st.position.z * 1e6,
                                "shift_px": [round(dy, 2), round(dx, 2)], "pnr": round(pnr, 1),
                                "lit": round(la, 2), "dsin": round(ds, 5)})
            if pnr >= p["pnr_min"] and abs(ds) > 0.3 * math.sin(alpha):
                return np.array([dy, dx]) * px * 1e9 / ds
        else:
            log["meas"].append({"alpha_deg": round(math.degrees(alpha), 3), "unlit": [la, lb]})
        sgn = 1 if k % 2 == 0 else -1                      # zig-zag sideways search: +d, -2d, +3d ...
        st.relative_move(StagePosition(x=sgn * (k + 1) * p["relocate_um"] * 1e-6))
    raise RuntimeError("no reliable tilt-pair correlation after relocating")


def move_z(m, z_target):
    m.specimen.stage.absolute_move(StagePosition(z=float(z_target)))


def run(microscope, **params):
    p = {k: v["default"] for k, v in SKILL["parameters"].items()}
    p.update(params)
    m = microscope
    st = m.specimen.stage
    log = {"meas": []}
    if abs(st.position.a or 0.0) > 1e-4:
        st.absolute_move(StagePosition(a=0.0))
    # near eucentric height the specimen is near focus and a thin specimen loses its contrast: image with an
    # objective defocus offset (does not change the tilt geometry), restored at the end
    foc = m.optics.focusing.tem
    df0 = foc.defocus
    foc.defocus = df0 + p["defocus_offset_um"] * 1e-6
    try:
        return _run(m, p, st, log)
    finally:
        foc.defocus = df0


def _run(m, p, st, log):
    a0 = math.radians(p["tilt0_deg"])
    af = math.radians(p["tilt_fine_deg"])
    # 1. calibration: shift per unit sin(tilt) at two heights a known step apart (readout units)
    z0 = st.position.z
    q0 = measure(m, p, a0, log)
    z0 = st.position.z
    move_z(m, z0 + p["cal_dz_um"] * 1e-6)
    z1 = st.position.z
    q1 = measure(m, p, a0, log)
    g = (q1 - q0) / ((z1 - z0) * 1e6)                     # nm of shift/sin(a) per um of z, image (y, x) vector
    gg = float(g @ g)
    log["gain_nm_per_um"] = [float(g[0]), float(g[1])]
    if gg < 1e-4 * (1e3) ** 2:
        raise RuntimeError("tilt shift does not change with z: calibration failed %s" % log)
    z_e = z1 - float(q1 @ g) / gg * 1e-6
    # 2. iterate: move, re-measure at the larger tilt, correct
    for it in range(int(p["max_iter"])):
        zc = st.position.z
        step = max(-p["max_step_um"] * 1e-6, min(p["max_step_um"] * 1e-6, z_e - zc))
        move_z(m, zc + step)
        zc = st.position.z
        q = measure(m, p, af, log)
        dz = -float(q @ g) / gg * 1e-6
        log.setdefault("dz_um", []).append(dz * 1e6)
        z_e = zc + dz
        if abs(dz) < p["done_um"] * 1e-6:
            break
    move_z(m, z_e)                                         # apply the last (small) measured correction too
    log["z_m"] = float(st.position.z)
    return log
