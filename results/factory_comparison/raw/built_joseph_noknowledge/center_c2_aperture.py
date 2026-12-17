SKILL = {"name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
         "description": "Null the movement of the beam disk centre between two C2 intensities, "
                        "both approached from below to cancel lens hysteresis, "
                        "by moving the C2 aperture, closed loop",
         "parameters": {}}

import time
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point

TOL_UM = 0.06      # stop when the measured error is below this
ACCEPT_UM = 0.12   # still reported as verified (the goal corresponds to about 0.2 um)
UNDERSHOOT = 0.03  # every intensity is approached from this far below


def disk(m):
    """Centre (nm, image axes), area fraction and validity of the beam disk."""
    r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, 0.2)
    a = np.asarray(r.data, float)
    s = 2 * float(r.metadata.binary_result.pixel_size.x) * 1e9
    n = a.shape[0] // 2
    b = a[:2 * n, :2 * n].reshape(n, 2, n, 2).mean(axis=(1, 3))
    b = ndi.gaussian_filter(b, 1.0)
    lo, hi = np.percentile(b, [1, 99])
    out = {"ok": False, "f": 0.0, "c": np.zeros(2)}
    if hi < 100 or hi < 5 * max(lo, 1.0):
        return out                      # no dark surround: the beam overfills the image
    mask = b > 0.5 * (lo + hi)
    lab, k = ndi.label(mask)
    if k == 0:
        return out
    if k > 1:
        sizes = ndi.sum(mask, lab, range(1, k + 1))
        mask = lab == (1 + int(np.argmax(sizes)))
    mask = ndi.binary_fill_holes(mask)
    yy, xx = np.nonzero(mask)
    edge = int(mask[0].sum() + mask[-1].sum() + mask[:, 0].sum() + mask[:, -1].sum())
    out["f"] = float(mask.mean())
    out["c"] = np.array([(xx.mean() - (n - 1) / 2) * s, (yy.mean() - (n - 1) / 2) * s])
    out["ok"] = edge == 0 and 0.04 < out["f"] < 0.65
    return out


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    opt = m.optics
    ap = opt.aperture_mechanisms.C2
    i0 = float(opt.intensity)
    p0 = ap.position
    start = np.array([p0.x, p0.y]) * 1e6
    pos = start.copy()
    log = []

    def move(p):
        ap.position = Point(float(p[0]) * 1e-6, float(p[1]) * 1e-6)

    def at(v):
        # The disk centre depends on the direction of the last lens change,
        # so the last change is always upward and of the same size.
        opt.intensity = max(0.0, float(v) - UNDERSHOOT)
        opt.intensity = float(v)
        return disk(m)

    def difference(levels):
        """Disk centre at level A minus disk centre at level B (nm)."""
        a = at(levels[0])
        if not a["ok"]:
            return None
        b = at(levels[1])
        if not b["ok"]:
            return None
        return a["c"] - b["c"]

    def find_levels():
        """Two usable intensities as far apart as possible."""
        good = []
        for d in np.arange(-0.12, 0.1201, 0.02):
            v = i0 + float(d)
            if 0.0 <= v <= 1.0 and at(v)["ok"]:
                good.append(v)
        if len(good) < 2 or good[-1] - good[0] < 0.015:
            return None
        return (good[0], good[-1])

    def calibrate(levels, p):
        """Response matrix in nm per um, from known aperture steps."""
        ref = difference(levels)
        if ref is None:
            return None
        cols = []
        for k in range(2):
            col = None
            for step in (4.0, -4.0):
                q = p.copy()
                q[k] += step
                move(q)
                d = difference(levels)
                if d is not None:
                    col = (d - ref) / step
                    break
            if col is None:
                move(p)
                return None
            cols.append(col)
        move(p)
        M = np.array(cols).T
        sv = np.linalg.svd(M, compute_uv=False)
        if sv[1] < 2.0 or sv[1] < 0.2 * sv[0]:
            return None
        return M

    levels = (i0 - 0.025, i0 + 0.05)
    M = np.array([[-26.1, 0.0], [0.0, 26.1]])
    verified = False
    err = None
    prev = None
    calibrated = False
    searches = 0
    reason = "iteration limit"

    try:
        for it in range(12):
            if time.time() - t0 > 100:
                reason = "time limit"
                break
            d = None
            if 0.0 <= levels[0] <= 1.0 and 0.0 <= levels[1] <= 1.0:
                d = difference(levels)
            if d is None:
                err = None
                if searches >= 3:
                    reason = "no usable beam disk"
                    break
                searches += 1
                found = find_levels()
                if found is None:
                    reason = "no usable pair of intensities"
                    break
                levels = found
                Mn = calibrate(levels, pos)
                if Mn is None:
                    reason = "calibration failed"
                    break
                M, calibrated, prev = Mn, True, None
                continue
            e = np.linalg.solve(M, d)
            err = float(np.hypot(e[0], e[1]))
            log.append([round(float(v), 3) for v in (pos[0], pos[1], e[0], e[1])])
            if err < TOL_UM:
                break
            # the last correction should have removed most of the error
            if prev is not None and err > 0.3 and err > 0.4 * prev and not calibrated:
                Mn = calibrate(levels, pos)
                calibrated = True
                if Mn is not None:
                    M = Mn
                    e = np.linalg.solve(M, d)
                    err = float(np.hypot(e[0], e[1]))
            prev = err
            stepv = -e
            size = float(np.hypot(stepv[0], stepv[1]))
            if size > 40.0:
                stepv = stepv * 40.0 / size
            pos = pos + stepv
            move(pos)
            err = None          # not yet measured at the new position
        if err is not None and err < ACCEPT_UM:
            verified = True
            reason = "disk centre does not move with C2 intensity"
    finally:
        opt.intensity = i0

    return {"verified": bool(verified),
            "reason": reason,
            "residual_um": err,
            "start_um": [float(v) for v in start],
            "final_um": [float(v) for v in pos],
            "levels": [float(v) for v in levels],
            "response_nm_per_um": [[float(v) for v in row] for row in M],
            "calibrated": calibrated,
            "log_pos_err_um": log,
            "t": round(time.time() - t0, 1)}
