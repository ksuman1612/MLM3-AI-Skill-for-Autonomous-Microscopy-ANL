Repair the skill for the task `center_c2_aperture`. This is iteration 2.

## Attempts so far

- v001: train 3/3, holdout 3/3, mean final error 0.001585, mean 3.9 s
    change made: **Plan (v001, not yet run on the twin)**



## The version just tested (v001)

```python
"""Centre the C2 condenser aperture: make the beam breathe concentrically when the C2 excitation changes.

D = centre(spread disc) - centre(converged disc), in half-field widths (hw), y up.
D is linear in the aperture offset and zero at the centred aperture."""
import math
import time

import numpy as np
from scipy import ndimage as ndi
from skimage.morphology import convex_hull_image

from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point

SKILL = {"name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
         "description": "Centre the C2 aperture by nulling the beam-centre shift between a converged and a spread beam.",
         "parameters": {"i_conv": 0.4723, "i_spread": 0.4440, "j_diag": -0.00659, "verify": True,
                        "blind_um": 0.5, "max_step_um": 15.0, "probe_um": 3.0, "max_frames": 44,
                        "size": 512, "exposure": 0.1}}


def _norm(v):
    return float(np.hypot(v[0], v[1]))


def _largest(mask):
    lab, n = ndi.label(mask)
    if n == 0:
        return None
    counts = np.bincount(lab.ravel())
    counts[0] = 0
    return lab == int(np.argmax(counts))


def _analyse(data):
    """Find the lit disc. Returns a dict; 'ok' is True only for a complete, regular disc inside the field."""
    a = np.asarray(data, dtype=float)
    if a.ndim == 3:
        a = a.mean(axis=2)
    ny, nx = a.shape
    half = nx / 2.0
    out = {"ok": False, "why": "", "x": 0.0, "y": 0.0, "xm": 0.0, "ym": 0.0, "r": 0.0, "frac": 0.0}

    s = ndi.gaussian_filter(a, 1.5 * nx / 512.0)
    bg, hi = np.percentile(s, [2.0, 99.9])
    if hi <= 0 or hi - bg <= 1e-9:
        out["why"] = "flat"
        return out
    if bg > 0.3 * hi:                      # no dark surround: field full of light, or no beam at all
        bg = 0.0

    core = _largest(s > bg + 0.35 * (hi - bg))
    if core is None:
        out["why"] = "nothing lit"
        return out
    level = float(np.median(s[core]))
    mask = s > bg + 0.4 * (level - bg)
    mask = ndi.binary_opening(mask, iterations=2)
    mask = _largest(mask)
    if mask is None:
        out["why"] = "no disc"
        return out
    mask = ndi.binary_fill_holes(mask)
    area = float(mask.sum())
    out["frac"] = area / mask.size
    if out["frac"] < 0.0008:
        out["why"] = "too small"
        return out

    try:
        hull = np.asarray(convex_hull_image(mask), dtype=bool)
    except Exception:
        hull = mask
    harea = float(hull.sum())
    rows, cols = np.nonzero(hull)
    mrows, mcols = np.nonzero(mask)
    cx0, cy0 = (nx - 1) / 2.0, (ny - 1) / 2.0
    out["x"] = float((cols.mean() - cx0) / half)
    out["y"] = float(-(rows.mean() - cy0) / half)
    out["xm"] = float((mcols.mean() - cx0) / half)
    out["ym"] = float(-(mrows.mean() - cy0) / half)
    out["r"] = math.sqrt(harea / math.pi) / half

    edge = (rows.min() <= 2 or cols.min() <= 2 or rows.max() >= ny - 3 or cols.max() >= nx - 3)
    solidity = area / max(harea, 1.0)
    aspect = (cols.max() - cols.min() + 1.0) / (rows.max() - rows.min() + 1.0)
    if edge:
        out["why"] = "touches frame edge"
    elif solidity < 0.85:
        out["why"] = "irregular (solidity %.2f)" % solidity
    elif not 0.75 < aspect < 1.33:
        out["why"] = "not round (aspect %.2f)" % aspect
    else:
        out["ok"] = True
    return out


class _Scope:
    """Thin wrapper: frame counting, aperture moves in um, disc and pair measurements."""

    def __init__(self, m, size, exposure, max_frames):
        self.m = m
        self.size, self.exposure, self.max_frames = size, exposure, max_frames
        self.frames = 0
        self.t0 = time.time()
        self.ap = m.optics.aperture_mechanisms.C2
        p = self.ap.position
        self.pos = np.array([p.x, p.y], dtype=float) * 1e6

    def set_ap(self, pos_um):
        pos_um = np.array(pos_um, dtype=float)
        self.ap.position = Point(float(pos_um[0] * 1e-6), float(pos_um[1] * 1e-6))
        self.pos = pos_um

    def disc(self, intensity):
        if self.frames >= self.max_frames:
            raise RuntimeError("frame budget used up")
        self.m.optics.intensity = float(intensity - 0.004)      # always approach from the same side
        self.m.optics.intensity = float(intensity)
        img = self.m.acquisition.acquire_camera_image(CameraType.BM_CETA, self.size, self.exposure)
        self.frames += 1
        d = _analyse(img.data)
        d["I"] = float(intensity)
        print("[%5.1fs] frame %d I=%.4f ok=%s x=%+.4f y=%+.4f r=%.3f %s"
              % (time.time() - self.t0, self.frames, intensity, d["ok"], d["x"], d["y"], d["r"], d["why"]))
        return d

    def pair(self, ia, ib):
        a = self.disc(ia)
        b = self.disc(ib)
        return _make_pair(a, b)


def _make_pair(a, b):
    return {"ok": bool(a["ok"] and b["ok"]), "a": a, "b": b,
            "D": np.array([b["x"] - a["x"], b["y"] - a["y"]]),
            "Dm": np.array([b["xm"] - a["xm"], b["ym"] - a["ym"]])}


def _calibrate(s, ia, ib, cur, probe_um):
    """Measure J = dD/d(aperture) [hw/um] by one probe step per axis; leaves the aperture where it was."""
    base = s.pos.copy()
    J = np.zeros((2, 2))
    for k in (0, 1):
        p, col = float(probe_um), None
        for _ in range(4):
            d = np.zeros(2)
            d[k] = p
            s.set_ap(base + d)
            pr = s.pair(ia, ib)
            if not pr["ok"]:
                p = -p if p > 0 else -p / 2.0             # other direction first, then a smaller step
                continue
            dD = pr["D"] - cur["D"]
            col = dD / p
            if _norm(dD) >= 0.008 or abs(p) >= 15.0:
                break
            p = float(np.clip(3.0 * p, -15.0, 15.0))      # weak response: larger probe
        if col is None:
            s.set_ap(base)
            raise RuntimeError("calibration failed on axis %d" % k)
        J[:, k] = col
    s.set_ap(base)
    sv = np.linalg.svd(J, compute_uv=False)
    print("calibrated J [hw/um] = %s, singular values %s" % (np.round(J, 5).tolist(), np.round(sv, 5).tolist()))
    if sv[1] < 1e-4 or sv[0] / sv[1] > 6.0:
        raise RuntimeError("ill-conditioned Jacobian")
    return J


def _best_pair(discs):
    """The two usable discs that are furthest apart in intensity."""
    good = [d for d in discs if d["ok"] and d["r"] <= 0.78]
    best = None
    for i in range(len(good)):
        for j in range(i + 1, len(good)):
            gap = abs(good[i]["I"] - good[j]["I"])
            if best is None or gap > best[0]:
                best = (gap, good[i], good[j])
    return best


def _find_pair(s, i0, discs):
    """Fallback: scan the intensity for two complete discs, lowering the magnification if needed."""
    grid = [i0, 0.4723, 0.4440, 0.4650, 0.4500, 0.4800, 0.4360, 0.4900]
    discs = list(discs)
    mag = s.m.optics.magnification
    for level in range(3):
        for inten in grid:
            if any(abs(d["I"] - inten) < 1e-4 for d in discs):
                continue
            discs.append(s.disc(inten))
            bp = _best_pair(discs)
            if bp is not None and bp[0] >= 0.02:
                return bp[1]["I"], bp[2]["I"]
        bp = _best_pair(discs)
        if bp is not None and bp[0] >= 0.01:
            return bp[1]["I"], bp[2]["I"]
        if level == 2:
            break
        now = float(mag.value.nominal)
        lower = [v for v in mag.available_values
                 if v.nominal <= 0.6 * now and "LM" not in str(v.objective_lens_mode).upper().split(".")[-1]]
        if not lower:
            break
        v = max(lower, key=lambda q: q.nominal)
        print("no usable disc pair at %g x, going to %g x" % (now, v.nominal))
        mag.value = v
        discs = []
    raise RuntimeError("no usable pair of beam discs found")


def run(microscope, i_conv=0.4723, i_spread=0.4440, j_diag=-0.00659, verify=True, blind_um=0.5,
        max_step_um=15.0, probe_um=3.0, max_frames=44, size=512, exposure=0.1, **_ignored):
    m = microscope
    i0 = float(m.optics.intensity)
    mag0 = float(m.optics.magnification.value.nominal)
    s = _Scope(m, size, exposure, max_frames)
    start = s.pos.copy()
    good_pos = start.copy()                # last position that a measurement supports
    print("start: I=%.4f mag=%g C2=(%.3f, %.3f) um" % (i0, mag0, start[0], start[1]))

    res = {"ok": False, "status": "", "start_um": start.tolist(), "used_defaults": False,
           "calibrations": 0, "iterations": 0, "steps_um": [], "D_hw": [], "D_mask_hw": []}

    try:
        ia, ib = float(i_conv), float(i_spread)
        J = np.diag([float(j_diag), float(j_diag)])
        cur = s.pair(ia, ib)
        defaults = (cur["ok"] and 16000 <= mag0 <= 25000
                    and 0.06 < cur["a"]["r"] < 0.20 and 0.48 < cur["b"]["r"] < 0.74)
        res["used_defaults"] = bool(defaults)
        confirmed = False                  # True once J is measured, or its prediction has been checked

        if not defaults:
            print("default setting not applicable: searching and calibrating")
            if not cur["ok"] or abs(cur["a"]["r"] - cur["b"]["r"]) < 0.06:
                ia, ib = _find_pair(s, i0, [cur["a"], cur["b"]])
                cur = s.pair(ia, ib)
                if not cur["ok"]:
                    raise RuntimeError("selected disc pair is not reproducible")
            J = _calibrate(s, ia, ib, cur, probe_um)
            res["calibrations"] += 1
            confirmed = True

        res["D_hw"].append(cur["D"].tolist())
        res["D_mask_hw"].append(cur["Dm"].tolist())
        limit = float(max_step_um)

        for it in range(10):
            res["iterations"] = it + 1
            step = -np.linalg.solve(J, cur["D"])
            est = _norm(step)
            print("iter %d: D=(%+.5f, %+.5f) hw -> step (%+.3f, %+.3f) um, |step|=%.3f"
                  % (it + 1, cur["D"][0], cur["D"][1], step[0], step[1], est))

            # Finish: small remaining step with a trusted J (or the one-shot mode).
            one_shot = (not verify) and defaults and est < 8.0
            if (confirmed and est < blind_um) or one_shot:
                if est > 0.02:
                    s.set_ap(s.pos + step)
                    res["steps_um"].append(step.tolist())
                good_pos = s.pos.copy()
                res["ok"] = True
                res["status"] = "converged"
                res["last_correction_um"] = est
                break

            if est > limit:
                step = step * (limit / est)
            old_pos, old = s.pos.copy(), cur
            pred = J @ step
            s.set_ap(old_pos + step)
            new = s.pair(ia, ib)
            allowed = _norm(old["D"] + pred) + 0.3 * _norm(pred) + 0.0015
            if not new["ok"] or _norm(new["D"]) > allowed:
                print("step did not behave as predicted: going back")
                s.set_ap(old_pos)
                if res["calibrations"] < 2:
                    J = _calibrate(s, ia, ib, old, probe_um)
                    res["calibrations"] += 1
                    confirmed = True
                    defaults = False
                else:
                    limit /= 2.0
                continue

            res["steps_um"].append(step.tolist())
            res["D_hw"].append(new["D"].tolist())
            res["D_mask_hw"].append(new["Dm"].tolist())
            if _norm(step) > 1.0:          # Broyden update from the measured response
                J = J + np.outer(new["D"] - old["D"] - pred, step) / float(step @ step)
            if it == 0 and defaults:
                err = np.linalg.solve(J, new["D"])
                res["one_shot_error_um"] = _norm(err)
                print("one-shot residual estimate: %.3f um" % res["one_shot_error_um"])
            confirmed = True
            cur = new
            good_pos = s.pos.copy()
        else:
            res["status"] = "iteration limit"
            s.set_ap(good_pos)

        res["J_hw_per_um"] = J.tolist()
        res["last_measured_shift_hw"] = _norm(cur["D"])
        res["intensities"] = [ia, ib]
        res["radii_hw"] = [cur["a"]["r"], cur["b"]["r"]]
    except Exception as exc:
        res["ok"] = False
        res["status"] = "error: %s" % exc
        print(res["status"], "- returning to the last good aperture position")
        s.set_ap(good_pos)
    finally:
        m.optics.intensity = i0
        if float(m.optics.magnification.value.nominal) != mag0:
            back = [v for v in m.optics.magnification.available_values if float(v.nominal) == mag0]
            if back:
                m.optics.magnification.value = back[0]

    res["final_um"] = s.pos.tolist()
    res["moved_um"] = _norm(s.pos - start)
    res["frames"] = s.frames
    res["seconds"] = time.time() - s.t0
    print("done: %s, C2=(%.3f, %.3f) um, moved %.3f um, %d frames, %.1f s"
          % (res["status"], s.pos[0], s.pos[1], res["moved_um"], s.frames, res["seconds"]))
    return res

```

## What happened

### seed 1: PASS in 2.5 s
check (ground truth): {"start": 0.34131281919078893, "end": 0.0011225043571819768}
returned: {"ok": true, "status": "converged", "start_um": [12.326358238283266, -5.710342306966546], "used_defaults": true, "calibrations": 0, "iterations": 2, "steps_um": [[6.743711462628501, -0.8627408432102385], [0.03475298894184187, 0.029479850187876896]], "D_hw": [[0.04444105853872182, -0.005685462156755472], [0.00022799163855524718, 0.00019339802282747343]], "D_mask_hw": [[0.044459327551844785, -0.005529920214593975], [0.00036189930642693824, 0.0002454180595528044]], "one_shot_error_um": 0.04557227015951091, "last_correction_um": 0.04557227015951091, "J_hw_per_um": [[-0.006556736381907226, -4.25550

### seed 2: PASS in 2.6 s
check (ground truth): {"start": 0.2856180927087552, "end": 0.0018513684060269867}
returned: {"ok": true, "status": "converged", "start_um": [19.10482268985361, -6.5436032999889076], "used_defaults": true, "calibrations": 0, "iterations": 2, "steps_um": [[-5.544728552469138, -1.2706548347882185], [-0.035775114117857866, -0.10071088695168398]], "D_hw": [[-0.03653976116077162, -0.00837361536125436], [-0.00023340415140205018, -0.000657058396193122]], "D_mask_hw": [[-0.03649273227131866, -0.00874039570073748], [-0.00015998263777117216, -0.0005213117135283163]], "one_shot_error_um": 0.10687629082607902, "last_correction_um": 0.10687629082607902, "J_hw_per_um": [[-0.006550005577335424, 9.16

### seed 3: PASS in 6.7 s
check (ground truth): {"start": 0.3249242043029516, "end": 0.001780208194122273}
returned: {"ok": true, "status": "converged", "start_um": [13.524319023266612, -7.914969021728809], "used_defaults": false, "calibrations": 1, "iterations": 2, "steps_um": [[5.783680047691238, 3.0690553048810023], [-0.026602270648720984, -0.11242444995592872]], "D_hw": [[-0.028146750801321563, -0.014251456221831327], [0.00013014774302411158, 0.0005336252478964632]], "D_mask_hw": [[-0.028135681718231442, -0.014258603103454393], [6.894280163716182e-05, 0.0005501581348279494]], "last_correction_um": 0.1155289476778912, "J_hw_per_um": [[0.004888614549190657, 8.850004541325955e-07], [4.305307219504196e-05, 0

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 2.5 s

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


## Optimise the score

v001 passed every seed with score 0.9894. The best version that passes every seed is v001: score 0.9894 (mean 3.2 s over train
and holdout seeds). Score = success rate / (1 + mean run seconds / 300); run time is almost exactly camera frames x
~1-2.5 s. Write a version with a higher score: the same reliability with less run time (fewer frames, fewer
iterations). Do not trade reliability for speed: one failed seed in three costs about 0.3, a saved frame about 0.005.
The factory stops when a version no longer raises the best score by at least 0.005.

Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]