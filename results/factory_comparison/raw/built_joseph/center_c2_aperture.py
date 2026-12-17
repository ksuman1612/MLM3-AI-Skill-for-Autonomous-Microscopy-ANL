import time
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point

SKILL = {
    "name": "center_c2_aperture",
    "task": "center_c2_aperture",
    "instrument": "TEM",
    "description": "Centres the C2 aperture by nulling the movement of the beam centre "
                   "between a converged and a spread C2 setting, then checks the result.",
    "parameters": {},
}

I_CONV = 0.4723            # converged beam, near crossover
I_SPREAD = 0.4440          # spread beam
SPREAD_OPTIONS = (0.4440, 0.4500, 0.4560)
GAIN = -0.00659            # signal (half-fields, y up) per um of aperture movement
DONE_UM = 0.10             # stop correcting below this error
OK_UM = 0.18               # verified below this error (task limit is about 0.2 um)
MAX_STEP_UM = 40.0


def beam_centre(img):
    """Centre of the lit area in half-fields (x right, y up), or None, plus info."""
    a = ndi.gaussian_filter(np.asarray(img, dtype=float), 1.5)
    h, w = a.shape
    flat = np.sort(a.ravel())
    bg = float(flat[: max(10, flat.size // 100)].mean())
    top = float(flat[-50:].mean())
    info = {"bg": round(bg, 2), "top": round(top, 2)}
    if top <= 0 or bg > 0.5 * top:
        info["fail"] = "no dark background"
        return None, info

    mask = a > bg + 0.2 * (top - bg)
    lab, n = ndi.label(mask)
    if n == 0:
        info["fail"] = "no beam"
        return None, info
    sizes = np.bincount(lab.ravel())
    sizes[0] = 0
    mask = ndi.binary_fill_holes(lab == int(np.argmax(sizes)))
    area = int(mask.sum())
    info["area_frac"] = round(area / float(mask.size), 5)
    if area < 20 or area > 0.92 * mask.size:
        info["fail"] = "lit area too small or fills the view"
        return None, info

    cy, cx = ndi.center_of_mass(mask)
    clipped = bool(mask[0].any() or mask[-1].any()
                   or mask[:, 0].any() or mask[:, -1].any())
    info["clipped"] = clipped
    if clipped:
        # Fit an ellipse to the part of the beam edge that is really visible.
        edge = mask & ~ndi.binary_erosion(mask, border_value=1)
        yy, xx = np.nonzero(edge)
        keep = (xx > 3) & (xx < w - 4) & (yy > 3) & (yy < h - 4)
        xx, yy = xx[keep], yy[keep]
        if xx.size < 60:
            info["fail"] = "too little beam edge visible"
            return None, info
        s = w / 2.0
        x = (xx - cx) / s
        y = (yy - cy) / s
        D = np.column_stack([x * x, x * y, y * y, x, y])
        use = np.ones(x.size, dtype=bool)
        p = None
        for _ in range(3):
            p = np.linalg.lstsq(D[use], np.ones(int(use.sum())), rcond=None)[0]
            res = np.abs(D @ p - 1.0)
            lim = 4.0 * 1.4826 * np.median(res[use]) + 1e-6
            new = res < lim
            if new.sum() < 40:
                break
            use = new
        A, B, C, d, e = p
        det = 4 * A * C - B * B
        if det <= 1e-9:
            info["fail"] = "edge is not an ellipse"
            return None, info
        x0 = (B * e - 2 * C * d) / det
        y0 = (B * d - 2 * A * e) / det
        if not np.isfinite(x0 + y0) or np.hypot(x0, y0) > 2.0:
            info["fail"] = "ellipse centre not plausible"
            return None, info
        cx += x0 * s
        cy += y0 * s

    half = w / 2.0
    c = np.array([(cx - (w - 1) / 2.0) / half, -(cy - (h - 1) / 2.0) / half])
    info["centre"] = [round(float(c[0]), 5), round(float(c[1]), 5)]
    return c, info


def run(microscope, **params) -> dict:
    t0 = time.time()
    m = microscope
    optics = m.optics
    c2 = optics.aperture_mechanisms.C2

    start_intensity = float(optics.intensity)
    p0 = c2.position
    start_pos = np.array([float(p0.x), float(p0.y)]) * 1e6   # um
    pos = start_pos.copy()
    log = []
    state = {"spread": I_SPREAD, "conv_first": True, "pictures": 0}

    def set_intensity(v):
        optics.intensity = v - 0.004      # always approach from the same side
        optics.intensity = v

    def set_pos(p):
        c2.position = Point(float(p[0]) * 1e-6, float(p[1]) * 1e-6)

    def picture(v):
        set_intensity(v)
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, 0.5)
        state["pictures"] += 1
        c, info = beam_centre(r.data)
        info["intensity"] = v
        log.append(info)
        return c

    def picture_spread():
        options = [v for v in SPREAD_OPTIONS if v >= state["spread"] - 1e-9]
        for v in options:
            c = picture(v)
            if c is not None:
                state["spread"] = v
                return c
        return None

    def signal():
        """Spread centre minus converged centre, scaled to the default spread."""
        if state["conv_first"]:
            conv = picture(I_CONV)
            spread = picture_spread() if conv is not None else None
        else:
            spread = picture_spread()
            conv = picture(I_CONV) if spread is not None else None
        state["conv_first"] = not state["conv_first"]
        if conv is None or spread is None:
            return None
        scale = (I_CONV - I_SPREAD) / (I_CONV - state["spread"])
        s = (spread - conv) * scale
        log.append({"signal": [round(float(s[0]), 5), round(float(s[1]), 5)],
                    "aperture_um": [round(float(pos[0]), 3), round(float(pos[1]), 3)]})
        return s

    J = GAIN * np.eye(2)
    calibrated = False
    verified = False
    err = None
    message = ""

    try:
        s = signal()
        if s is None:
            message = "beam could not be measured at the start"
        else:
            for _ in range(6):
                step = -np.linalg.solve(J, s)
                err = float(np.hypot(step[0], step[1]))
                if err <= DONE_UM:
                    break
                if err > MAX_STEP_UM:
                    step = step * (MAX_STEP_UM / err)
                before = s
                pos = pos + step
                set_pos(pos)
                s = signal()
                if s is None:
                    message = "beam lost after an aperture move"
                    break

                left = -np.linalg.solve(J, s)
                err = float(np.hypot(left[0], left[1]))
                poor = (np.linalg.norm(s) > 0.35 * np.linalg.norm(before)
                        and err > 0.5)
                if poor and not calibrated:
                    # The default response does not hold here: measure it.
                    calibrated = True
                    if np.linalg.norm(s) > np.linalg.norm(before):
                        pos = pos - step
                        set_pos(pos)
                        s = signal()
                        if s is None:
                            message = "beam lost during calibration"
                            break
                    base = pos.copy()
                    Jm = np.zeros((2, 2))
                    good = True
                    for k in range(2):
                        d = np.zeros(2)
                        d[k] = 4.0
                        pos = base + d
                        set_pos(pos)
                        sk = signal()
                        if sk is None:
                            good = False
                            break
                        Jm[:, k] = (sk - s) / 4.0
                    pos = base
                    set_pos(pos)
                    if not good:
                        message = "beam lost during calibration"
                        s = None
                        break
                    sv = np.linalg.svd(Jm, compute_uv=False)
                    if sv[1] < 0.15 * abs(GAIN):
                        message = "measured aperture response is not usable"
                        s = None
                        break
                    J = Jm
                    log.append({"measured_response_per_um":
                                [[round(float(v), 6) for v in row] for row in J]})

            if s is not None:
                left = -np.linalg.solve(J, s)
                err = float(np.hypot(left[0], left[1]))
                verified = bool(err <= OK_UM)
                message = ("beam centre stays fixed when the beam spreads" if verified
                           else "residual misalignment is above the limit")
            else:
                err = None
    finally:
        if not verified:
            set_pos(start_pos)
        set_intensity(start_intensity)

    final = pos if verified else start_pos
    return {
        "verified": verified,
        "message": message,
        "residual_um": None if err is None else round(err, 4),
        "aperture_start_um": [round(float(v), 3) for v in start_pos],
        "aperture_final_um": [round(float(v), 3) for v in final],
        "calibrated_at_run_time": calibrated,
        "pictures": state["pictures"],
        "run_time_s": round(time.time() - t0, 2),
        "log": log,
    }
