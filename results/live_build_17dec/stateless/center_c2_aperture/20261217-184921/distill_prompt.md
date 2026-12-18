The factory run for the task `center_c2_aperture` has ended with status: success (score stopped improving).

Your job now is not to write a skill but to update the factory's lesson files, so that the next run (of this task,
and of new tasks on the same microscope) reaches a working skill in fewer iterations.

## Attempt history of this run

- v001: train 3/3, holdout 3/3, mean final error 0.001585, mean 3.9 s
    change made: **Plan (v001, not yet run on the twin)**
- v002: train 3/3, holdout 3/3, mean final error 0.0009605, mean 1.5 s
    change made: **Diagnosis (v001 passed everything, so this is a speed repair)**
- v003: train 3/3, holdout 3/3, mean final error 0.001024, mean 1.4 s
    change made: **Diagnosis**

## The reasoning written with each attempt

### v001
**Plan (v001, not yet run on the twin)**

- **Measure:** take one converged frame (I = 0.4723) and one spread frame (I = 0.4440). D = centre(spread) − centre(converged), and D is zero when C2 is centred. The tolerance (~0.2 µm) is only ~0.34 px of D, so I use the centroid of the disc's convex hull, which Au particles biting into the edge barely bias. The plain mask centroid is logged for comparison.
- **Correct:** Newton step Δa = −J⁻¹·D. It starts from the Jacobian known from earlier runs (−0.00659 hw/µm on both axes), used only if magnification and both disc radii look as expected.
- **Calibrate at run time:** a second pair after the step checks the prediction and refines J (Broyden update). If the defaults don't apply or the prediction fails, the skill goes back and measures the full 2x2 J from probe steps.
- **Stop:** once J is confirmed and the estimated residual is < 0.5 µm, apply that last small step and finish. This normally takes 4 frames, about 14 s going by earlier runs.
- **Avoid making things worse:** step and frame limits, rejection of clipped or irregular discs, and a return to the last good position after a bad step. Intensity and magnification are always restored.
- **If no usable disc is found:** scan the intensity, then lower the magnification.
- **Next speed-up:** earlier runs passed 6/6 seeds with 2 frames, but this centroid code is new, so `verify=True` is the default. If `one_shot_error_um` stays below ~0.1 on the feedback seeds, set `verify=False`.

### v002
**Diagnosis (v001 passed everything, so this is a speed repair)**

- **Seeds 1 and 2:** the second frame pair only confirmed the first step, with residuals of 0.046 and 0.107 µm against a tolerance of about 0.2 µm. The mask centroid gives a better first step than the convex-hull centroid. On seed 2 in y, the total correction was 1.372 µm; mask predicts about 1.33 and hull 1.27. The measured Jacobians are -0.00656 and -0.00655 hw/µm.
- **Seed 3:** the slow run came from my own validity check. The calibrated J is +0.00489, which is the default scaled to the pair 0.4440/0.4650, so the 0.4723 frame had been rejected. The log line with the reason isn't in the feedback. The likely cause is the roundness test, because astigmatism elongates the disc near crossover. An ellipse still has a valid centroid.
- **Seed 3's substitute pair** was about 0.25 µm off in y with the default J, so a one-shot step from a substitute pair isn't safe.

**Changes**
1. D now uses the mask centroid, and the hull centroid is only a cross-check. The default J is -0.00656.
2. Smooth elongated discs are accepted but flagged.
3. If both discs are regular, the two centroids agree and the step is under 8 µm, the skill applies one step and stops (2 frames). Otherwise it measures a second pair and corrects (4 frames). The full search and calibration fallback stays.

I expect about 1.3 s on regular seeds and 2.5 s on flagged ones, based on v001's frame times. This version has not been run yet.

### v003
**Diagnosis**

- v002 passed all 6 seeds, and nothing is broken. The only avoidable cost is on seed 3, which used 4 frames (2.1 s) where seeds 1 and 2 used 2 frames (1.2 s).
- **Cause:** seed 3's converged disc had a bounding-box aspect of exactly 0.75. The "regular" test needs more than 0.75, so the skill took a second pair to verify the step. Seed 2, at 0.82, only just avoided this.
- **The check wasn't needed:** after seed 3's first step the remaining shift was (+0.00005, -0.00009) hw, or about 0.016 µm. The tolerance is about 0.2 µm. The converged disc is a smooth ellipse (solidity 0.984), and its mask and hull centroids agreed to about 0.0001 hw.

**Change (one only)**

- A smooth ellipse with aspect 0.60-1.67 and solidity of at least 0.97 now also counts as regular, so it can take the one-shot step.
- The other one-shot guards are unchanged: radius windows, mask/hull agreement, step under 8 µm, and disc clear of the frame edge. Less regular discs are still verified, and the search and calibration fallback is the same.

**Expected gain**

- Seeds like seed 3 should drop from about 2.1 s to 1.2 s. The mean would go from about 1.4 s to 1.2 s, and the score from 0.9954 to about 0.996.
- That is below the factory's 0.005 threshold. No version can reach it, because a perfect score of 1.0 is only 0.0046 above v002.
- I don't recommend going below 2 frames, since one intensity can't separate beam position from aperture offset.
- This version has not been run on the twin yet.

## Best version of this run

```python
"""Centre the C2 condenser aperture: make the beam breathe concentrically when the C2 excitation changes.

D = centre(spread disc) - centre(converged disc), in half-field widths (hw), y up.
D is linear in the aperture offset and zero at the centred aperture.
Regular case: one measured pair and one step (2 frames). Anything unusual: verify, or search and calibrate."""
import math
import time

import numpy as np
from scipy import ndimage as ndi
from skimage.morphology import convex_hull_image

from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point

SKILL = {"name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
         "description": "Centre the C2 aperture by nulling the beam-centre shift between a converged and a spread beam.",
         "parameters": {"i_conv": 0.4723, "i_spread": 0.4440, "j_diag": -0.00656, "verify": False,
                        "one_shot_um": 8.0, "agree_hw": 0.001, "blind_um": 0.5, "max_step_um": 15.0,
                        "probe_um": 3.0, "max_frames": 44, "size": 512, "exposure": 0.1}}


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
    """Find the lit disc. 'ok': complete smooth disc inside the field; 'regular': ok and also round.

    x, y are the centroid of the filled mask; xh, yh the centroid of its convex hull (cross-check)."""
    a = np.asarray(data, dtype=float)
    if a.ndim == 3:
        a = a.mean(axis=2)
    ny, nx = a.shape
    half = nx / 2.0
    out = {"ok": False, "regular": False, "why": "", "x": 0.0, "y": 0.0, "xh": 0.0, "yh": 0.0,
           "r": 0.0, "frac": 0.0, "aspect": 0.0, "solidity": 0.0}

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
    out["x"] = float((mcols.mean() - cx0) / half)
    out["y"] = float(-(mrows.mean() - cy0) / half)
    out["xh"] = float((cols.mean() - cx0) / half)
    out["yh"] = float(-(rows.mean() - cy0) / half)
    out["r"] = math.sqrt(harea / math.pi) / half

    edge = (rows.min() <= 2 or cols.min() <= 2 or rows.max() >= ny - 3 or cols.max() >= nx - 3)
    solidity = area / max(harea, 1.0)
    aspect = (cols.max() - cols.min() + 1.0) / (rows.max() - rows.min() + 1.0)
    out["solidity"], out["aspect"] = float(solidity), float(aspect)
    if edge:
        out["why"] = "touches frame edge"
    elif solidity < 0.85:
        out["why"] = "irregular (solidity %.2f)" % solidity
    elif 0.75 < aspect < 1.33:
        out["ok"] = True
        out["regular"] = True
    elif 0.4 < aspect < 2.5 and solidity >= 0.92:
        out["ok"] = True                   # smooth ellipse: centroid is valid, but verify the step
        out["why"] = "elongated (aspect %.2f)" % aspect
    else:
        out["why"] = "not round (aspect %.2f, solidity %.2f)" % (aspect, solidity)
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
        print("[%5.1fs] frame %d I=%.4f ok=%s x=%+.4f y=%+.4f r=%.3f asp=%.2f sol=%.3f %s"
              % (time.time() - self.t0, self.frames, intensity, d["ok"], d["x"], d["y"], d["r"],
                 d["aspect"], d["solidity"], d["why"]))
        return d

    def pair(self, ia, ib):
        a = self.disc(ia)
        b = self.disc(ib)
        return _make_pair(a, b)


def _make_pair(a, b):
    return {"ok": bool(a["ok"] and b["ok"]), "regular": bool(a["regular"] and b["regular"]), "a": a, "b": b,
            "D": np.array([b["x"] - a["x"], b["y"] - a["y"]]),
            "Dh": np.array([b["xh"] - a["xh"], b["yh"] - a["yh"]])}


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


def run(microscope, i_conv=0.4723, i_spread=0.4440, j_diag=-0.00656, verify=False, one_shot_um=8.0,
        agree_hw=0.001, blind_um=0.5, max_step_um=15.0, probe_um=3.0, max_frames=44, size=512,
        exposure=0.1, **_ignored):
    m = microscope
    i0 = float(m.optics.intensity)
    mag0 = float(m.optics.magnification.value.nominal)
    s = _Scope(m, size, exposure, max_frames)
    start = s.pos.copy()
    good_pos = start.copy()                # last position that a measurement supports
    print("start: I=%.4f mag=%g C2=(%.3f, %.3f) um" % (i0, mag0, start[0], start[1]))

    res = {"ok": False, "status": "", "start_um": start.tolist(), "used_defaults": False, "one_shot": False,
           "calibrations": 0, "iterations": 0, "steps_um": [], "D_hw": [], "D_hull_hw": []}

    try:
        ia, ib = float(i_conv), float(i_spread)
        J = np.diag([float(j_diag), float(j_diag)])
        cur = s.pair(ia, ib)
        res["first_checks"] = [[d["why"], d["r"], d["aspect"], d["solidity"]] for d in (cur["a"], cur["b"])]
        defaults = (cur["ok"] and 16000 <= mag0 <= 25000
                    and 0.05 < cur["a"]["r"] < 0.22 and 0.48 < cur["b"]["r"] < 0.74)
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
        res["D_hull_hw"].append(cur["Dh"].tolist())
        limit = float(max_step_um)

        for it in range(10):
            res["iterations"] = it + 1
            step = -np.linalg.solve(J, cur["D"])
            est = _norm(step)
            disagree = _norm(cur["D"] - cur["Dh"])
            print("iter %d: D=(%+.5f, %+.5f) hw -> step (%+.3f, %+.3f) um, |step|=%.3f, mask-hull %.5f hw"
                  % (it + 1, cur["D"][0], cur["D"][1], step[0], step[1], est, disagree))

            # Finish: clean first pair in the known regime, or a small remaining step with a trusted J.
            one_shot = (it == 0 and defaults and not verify and cur["regular"]
                        and est < one_shot_um and disagree < agree_hw)
            if one_shot or (confirmed and est < blind_um):
                if est > 0.02:
                    s.set_ap(s.pos + step)
                    res["steps_um"].append(step.tolist())
                good_pos = s.pos.copy()
                res["ok"] = True
                res["one_shot"] = bool(one_shot)
                res["status"] = "one-shot" if one_shot else "converged"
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
            res["D_hull_hw"].append(new["Dh"].tolist())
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

## Current general lessons (all tasks, this microscope and API)

- (Built-in general lessons, curated from development runs on the Titan twin and updated by later task runs.
  Task-independent; measurements in a run override them.)
- Frame cost: one BM_CETA frame takes about 1.5-4 s on the twin, depending on server load.
  - Size and exposure do not change the cost for 128-512 px requests: 128/256 px still return 512x512 frames in the
    same time, and exposure 0.02-0.5 s costs the same. 1024 px frames are slower.
  - Lens, aperture, stage and read calls cost ~0.02-0.07 s each. Run time ≈ frames x frame time + CPU.
- CPU can dominate:
  - Masked Gaussian backgrounds with sigma up to 256 px on 1024² frames took ~60 s of a 92 s run.
  - Do large-sigma blurs on binned images, cache FFT kernels, and avoid repeated full-frame filter banks.
  - Print the elapsed time per frame so CPU and camera time can be told apart.
- Frame economy (confirmed on four tasks: 11->5, 12->2, 5->1, 4->2 frames, every seed passing):
  - Every frame must carry new information. Reuse the first frame as one end of a measured pair, and as a data tile.
  - Instrument properties are the same on every seed (lens crossover, Jacobian scale and rotation, shift directions,
    estimator bias). Build them in as defaults, check them in the run, and fall back to the full measurement only
    when a check fails.
  - Ladder that worked: (1) a robust full calibration that logs everything; (2) defaults plus one measured correction
    and a verification; (3) a one-shot correction once the logs prove it.
  - Drop verification frames when ground truth shows the first estimate is well inside the tolerance.
- Feedback strategy:
  - Training stops at the first failed seed, so a failing skill only ever gets feedback on seed 1.
  - Return several alternative estimates as diagnostics (e.g. counts with and without splitting, different
    thresholds). Compare them with the reported truth and you get the fix in one iteration instead of several.
  - Once a version passes, change one thing per version. A speed change (e.g. a different magnification) can silently
    break the analysis tuned at the old setting.
  - When a metric is stuck at the same value across versions whatever you change, stop tuning that component.
    A/B-test the remaining hypotheses one per version, using the returned counts as the probe.
- Error budget: reconstruct each seed's true offset as final readback minus the final metric. Compare it with every
  logged estimate to get bias and spread. Accept a one-shot step when the residual is ≤ half the tolerance.
- Sign ambiguity: make an unsigned estimator signed from a measured instrument direction (cos > 0.999 across seeds).
  Never fill in a failed axis by assuming det = +1; mirrored camera mappings are possible.
- Constant bias: a symmetric +S/-S pair cancels it ((E+ - E-)/2). Do not fit a scale from the sum.
- Illumination depends on magnification (default C2 / intensity ~0.457):
  - It fills the field at ~80-100 kx (at 80 kx a dark corner still shows), lights only ~37 % of the field width at
    ~20 kx, and ~2 % at ~7 kx. The lit disc is ~1.1 µm across in specimen space.
  - Always check the lit fraction of the first frame before any analysis; restrict statistics to the lit disc.
  - Spreading the beam lowers the dose. Raise the exposure instead of trusting full-field statistics.
- Pixel size: the metadata pixel size matches stage-step calibration within ~0.1 % (2.306 vs 2.307 and 1.515 vs
  1.513 nm/px measured). Trust it for scale; measure only the rotation/sign.
- Phase correlation that worked (512 px meso frames with dense texture): smooth sigma 1, flat-field by a sigma-24
  blur, Hann window, whitened cross-power with Gaussian low-pass (0.15 cycles/px), parabolic subpixel peak.
  Judge by PSR (sidelobes outside 13x13): noise ~6-7, good pairs 150-300.
- Sparse particles on shot noise: whitened phase correlation fails (PSR ~8). What worked instead:
  - Correlate particle maps (z above ~3.5σ, clipped, blurred 1.5 px), normalised by the overlap of the valid masks.
    Search only an annulus around the expected shift length.
  - Accept with z > 7-8 and peak/second > 1.2-1.3. Solve the 2x2 matrix by least squares over the stage-step pairs.
    Residual ~0.0-0.05 px.
- Blind rotation+scale searches between sparse particle maps are ambiguous (peak/2nd ~1.09). Measure the geometry.
- Failure modes that read as confident small shifts:
  - The specimen leaves the field, or a static beam-disc edge dominates: the correlation returns ~0 with high PSR.
  - The shift exceeds half the field and wraps round. Keep the worst-case shift below ~0.4 field.
- Stage: `absolute_move(StagePosition(x=, y=))` moves both axes in one call. Read the position back after each move.
  Backlash exists unless the task says otherwise.
- Apertures are set exactly. Defocus showed no history effect. Other settings show history effects of
  ~3e-3-5e-3 of the half-field; approach each setting from the same side.
- Particle images on the twin carry Fresnel fringes/halos, so blobs are thin and irregular (median area ~90 px but
  inscribed radius ~2 px at 1.5 nm/px).
  - Splitting blobs by intensity maxima, by area ratio or by distance-transform h-maxima overcounts by 30-110 %.
  - One detection per hysteresis blob was accurate to ~1-3 %.
- Restore magnification, intensity, defocus, tilt and stage in `finally`. Print every per-frame measurement.

## Current lessons for `center_c2_aperture`

- Status: solved. 2-frame skill (v003/v004), 6/6 seeds, ~6.5 s, final metric 0.0004-0.002 vs tolerance 0.01.
  Run history: v001 full calibration (10-12 frames, 42 s), v002 default + verify (4 frames, 14 s), v003 one-shot (2 frames).
- Signal: D = centroid(spread disc) - centroid(converged disc), in hw units with y up.
  - D is linear in the C2 aperture offset and is zero at the centred aperture.
  - The seed's beam or column misalignment ("slight") did not bias it.
  - One frame cannot work: a single intensity cannot separate the beam-axis position from the aperture offset.
- Instrument properties (same on all seeds, about 20 kx, default spot size, BM_CETA 512 px):
  - Converged disc (r ≈ 0.12 hw) at intensity Is = 0.4723; spread disc (r ≈ 0.6 hw, still inside the field) at Il = 0.4440.
    The spread across seeds is ±0.0004. The default intensity 0.457 lies between them.
  - Lowering the intensity spreads the beam in this range. The radius model is r ≈ g·|I - Ix|.
  - Jacobian dD/d(aperture) ≈ diag(-0.00659, -0.00659) hw/µm. Off-diagonal terms are < 1.5 %, diagonal spread ~2 %.
    There is no rotation and the sign is negative on both axes.
  - Hidden metric ≈ 0.05 per µm of aperture offset, so the tolerance 0.01 ≈ 0.2 µm.
  - Required corrections on all seeds seen were ~6-7 µm.
- Error budget of the one-shot step:
  - The default-Jacobian step error is ≤ ~1.3 % of the step length, plus a ~0.025 µm bias that persists even after
    re-measurement.
  - A step < 8 µm therefore lands at ≤ ~0.1 µm (≤ half the tolerance).
- Procedure that works:
  1. Read I0 and the aperture position once.
  2. Measure the converged disc at Is and the spread disc at Il (same-side approach: write I - 0.004, then I).
     Compute D.
  3. Validity check: both frames ok (not edge, frac < 0.97), and the radius difference is ≥ 0.06 hw.
  4. Newton step Δa = -J_def⁻¹·D. If |Δa| < 8 µm, apply it and stop (2 frames).
  5. If |Δa| ≥ 8 µm, apply it, re-measure the pair, Broyden-update J, then take a blind final step once the estimated
     residual is < 0.5 µm. This path is untested so far (no seed needed it) (unconfirmed).
  6. Fallback (implemented, never triggered on any seed so far):
     - search intensities until a disc is visible, lowering the magnification if needed;
     - measure the radius slope;
     - choose a pair with r ≈ 0.12 and r ≤ 0.6 hw, keeping the predicted spread disc inside 0.88 hw;
     - calibrate J from 2 µm probes (×4 if the response is weak, halved if a frame is invalid);
     - iterate with step limits, Broyden updates and revert-to-best.
  7. Restore the intensity to I0 (a single write).
- v001's full calibration also passed with large margin (error ~0.001). Use it to re-measure the defaults if the
  magnification, camera or instrument differs from the above.
- What did not help: trimming non-frame calls in v004 (6.6 s vs 6.5 s, within timing noise).
  A second measured pair after the first step reduced the error only marginally, because of the persistent bias.

---

Rewrite both lesson files. Rules:
- Keep what is still true, correct what this run showed to be wrong, add what this run taught. Merge, don't append
  a diary.
- General lessons: facts about the microscope, the AutoScript API, image analysis and robust procedure design that
  would help on any task (e.g. how a call behaves, units, signs, timing, what made a procedure robust).
- Task lessons: what worked and what failed for `center_c2_aperture`, with the reason, and the procedure that worked (as steps,
  not code), including measured scales that are properties of the instrument.
- Never include seed numbers or values that only describe one seed's starting state; lessons must hold on any seed.
- Mark anything not yet confirmed by a passing run as "(unconfirmed)".
- At most ~40 lines per file, plain markdown bullets.

Answer with exactly two fenced blocks, in this order:

```general
...
```

```task
...
```
