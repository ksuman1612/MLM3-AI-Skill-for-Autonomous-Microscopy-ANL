The factory run for the task `center_c2_aperture` has ended with status: success (score stopped improving).

Your job now is not to write a skill but to update the factory's lesson files, so that the next run (of this task,
and of new tasks on the same microscope) reaches a working skill in fewer iterations.

## Attempt history of this run

- v001: train 3/3, holdout 3/3, mean final error 0.0008529, mean 42.1 s
    change made: **Diagnosis / plan (first version, no feedback yet)**
- v002: train 3/3, holdout 3/3, mean final error 0.001273, mean 14.3 s
    change made: **Diagnosis**
- v003: train 3/3, holdout 3/3, mean final error 0.001172, mean 6.5 s
    change made: **Diagnosis**
- v004: train 3/3, holdout 3/3, mean final error 0.001243, mean 6.6 s
    change made: **Diagnosis**

## The reasoning written with each attempt

### v001
**Diagnosis / plan (first version, no feedback yet)**

- **Signal.** With the beam on the C2 lens axis, an off-centre C2 aperture makes the lit-disc centroid move when the C2 excitation changes. The quantity I measure is D = c(I_l) − c(I_s): the centroid of a spread disc minus that of a converged disc, in half-width units with y up. D is linear in the aperture offset and is zero when the aperture is centred.
- **Image analysis.** Smooth the frame (σ = 1) and threshold at 18 % of the plateau above background. Keep the largest blob and fill its holes. Reject a frame if no beam is visible, the blob touches the edge, or it covers more than 97 % of the field.
- **Intensity pair.** One frame at the default intensity, then one or more trial steps to measure the radius slope. This gives a linear model r = g·|I − Ix|. From it I pick I_s (radius about 0.12 hw) and I_l (largest radius that stays inside the field, using a linear centroid prediction).
  - Both frames are verified, with fallbacks if they fail.
  - Each intensity write approaches from the same side (I − eps, then I), so the lens history is the same in every frame.
- **Calibration.** Measure D at a0, a0 + p·x̂ and a0 + p·ŷ, with p = 2 µm.
  - p is enlarged if the response is below the noise and halved if the disc leaves the field.
  - This gives the 2×2 Jacobian J, plus the spread-disc centroid Jacobian, used to keep the disc in the field.
- **Correction.** Step Δa = −J⁻¹·D, limited to a maximum step and scaled down if the p

### v002
**Diagnosis**

- v001 passed all 6 seeds with large margin: final error 0.0006–0.0010 against a tolerance of 0.01. Its cost is frames, about 10–12 per seed at ~4 s each.
- Per-seed spending was: 1 find, 1 slope, 2 pair, 4 calibration probes, 2+ per iteration.
- The logs show these quantities are instrument properties, the same on every seed:
  - Intensity pair: Is ≈ 0.4723, Il ≈ 0.4440, with spread ±0.0004.
  - Jacobian: ≈ diag(−0.0066, −0.0066) hw/µm, with off-diagonal terms below 1.5 % and diagonal spread about 2 %.
- The ground-truth metric is 0.05 per µm of aperture offset, so the tolerance 0.01 equals 0.2 µm.
- With a 2–3 % Jacobian error, one blind Newton step from a ~7 µm offset leaves ~0.2 µm. That is too close to the tolerance, so one more measured pair is needed.

**Changes**

- **Fast path:** measure D0 at the default pair (2 frames), take a Newton step with the default Jacobian, then measure D1 (2 frames).
- **Final step:** Broyden-update the Jacobian from the real step, then take a final blind step. That is 4 frames instead of 10–12.
- **Extra iterations:** if the estimated residual after D1 is still > 0.5 µm, do further measured iterations with Broyden updates.
- **Checks:** both discs must be valid with a clear radius difference, and |D1| must be well below |D0|.
- **Fallback:** if any check fails, the whole v001 procedure (search, pair choice, run-time calibration) runs from the best valid point.
- **Unchanged:** same-side lens approach, measurement order, and

### v003
**Diagnosis**

- v002 passed every seed with 4 frames: one measured pair (2 frames), a Newton step with the default Jacobian, a second pair (2 frames), then a blind step.
- The second pair adds little. After the first default-J step the residual was already |D| = 0.0002–0.0005 hw. That is 0.014–0.07 µm of aperture error, or ≤0.0036 in metric units.
- The twin metric scales at about 0.05 per µm (0.341/6.8, 0.286/5.7 and 0.325/6.5 µm). So the tolerance of 0.01 is about 0.2 µm.
- The first-step error is at most about 1.3 % of the step length. The rest of the final error is a ~0.025 µm bias that stays even after the second correction.
- For steps below about 8 µm (all seeds seen so far needed 5.7–6.8 µm), one measured pair plus the default-J step lands at an estimated ≤0.005 metric. That is half the tolerance.
- **Change:** if the first Newton step is shorter than `one_shot_max_m` = 8 µm and the first pair is valid, apply it and stop. That is 2 frames instead of 4.
- Larger steps, or any invalid frame, still use the full v002 path: the verification pair, Broyden update and blind step, or the legacy calibration.
- The default Jacobian is refined to −0.00659 hw/µm, the mean of the Broyden-updated diagonals over the three seeds.

### v004
**Diagnosis**

- v003 passes every seed with 2 frames (spread and converged disc, then one blind Newton step with the default Jacobian).
- Final errors were 0.0004–0.002 against a tolerance of 0.01, so accuracy has about a 5× margin.
- One frame cannot work. The signal is the difference between the spread and converged beam centres. With a single intensity, the beam axis position (set by the seed's column misalignment) cannot be told apart from the aperture offset. A 1-frame skill would be a blind gamble, and a failed seed costs far more than a frame.
- What remains is non-frame overhead. 2 frames took 5.6–8.8 s, about 0.5–1 s more than the frames alone. The extra calls are:
  - an unconditional magnification read at start (the fast path never uses it);
  - a redundant three-write intensity restore in `finally` (an approach write, the value, then the value again);
  - some extra position reads.

**Changes (no change to the measurement or the controller):**

- The magnification is now read only when the legacy fallback runs.
- The intensity restore is a single write, and is skipped if the intensity is already at I0.
- The aperture position is read once.
- Fast path, legacy fallback, defaults and thresholds are unchanged, so reliability is the same.

## Best version of this run

```python
"""Centre the C2 condenser aperture: make the beam 'breathe concentrically'.

Signal D = centroid(spread disc) - centroid(converged disc) (hw units, y up). D is linear in the
aperture offset and vanishes at the centred aperture.
Fast path: default intensity pair + default Jacobian (instrument properties, same on all seeds),
one Newton step. If the step is short (< one_shot_max) it is applied blind (2 frames total);
otherwise one re-measurement with Broyden update and a blind final step.
Fallback: full procedure (search, pair choice, run-time Jacobian calibration)."""
import math
import time
import numpy as np
from scipy import ndimage
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point

SKILL = {"name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
         "description": "Centre the C2 aperture so the beam centre stays put when the C2 intensity changes.",
         "parameters": {"probe_m": 2e-6, "tol_m": 1.5e-8, "max_iter": 6, "step_max_m": 100e-6,
                        "r_small": 0.12, "r_large": 0.6, "exposure_s": 0.05,
                        "Is_def": 0.4723, "Il_def": 0.4440, "J_def_hw_per_um": -0.00659,
                        "blind_max_m": 0.5e-6, "fast_iter": 4, "one_shot_max_m": 8e-6}}


def _analyze(a):
    a = ndimage.gaussian_filter(np.asarray(a, dtype=float), 1.0)
    n0, n1 = a.shape
    res = {"ok": False, "visible": False, "cx": float("nan"), "cy": float("nan"),
           "r": float("nan"), "frac": 0.0, "edge": False, "status": "flat"}
    bg = float(np.percentile(a, 1))
    mx = float(a.max())
    if mx <= 0 or (mx - bg) < 0.5 * mx:
        return res
    hi = a > bg + 0.5 * (mx - bg)
    plateau = float(np.median(a[hi]))
    thr = bg + 0.18 * (plateau - bg)
    mask = a > thr
    lab, n = ndimage.label(mask)
    if n == 0:
        return res
    sizes = ndimage.sum(mask, lab, range(1, n + 1))
    k = int(np.argmax(sizes)) + 1
    blob = ndimage.binary_fill_holes(lab == k)
    area = float(blob.sum())
    outside = a[~mask]
    sig = float(outside.std()) if outside.size > 100 else 0.0
    if area < 12 or (plateau - bg) < 6.0 * sig:
        res["status"] = "noise"
        return res
    frac = area / float(n0 * n1)
    edge = bool(blob[0, :].any() or blob[-1, :].any() or blob[:, 0].any() or blob[:, -1].any())
    rows, cols = np.nonzero(blob)
    res.update(visible=True, frac=frac, edge=edge,
               cx=float((cols.mean() - (n1 - 1) / 2.0) / (n1 / 2.0)),
               cy=float(-(rows.mean() - (n0 - 1) / 2.0) / (n0 / 2.0)),
               r=float(math.sqrt(area / math.pi) / (n1 / 2.0)))
    res["ok"] = (not edge) and frac < 0.97
    res["status"] = "ok" if res["ok"] else ("edge" if edge else "full")
    return res


class _Ctx:
    def __init__(self, m, exposure):
        self.m = m
        self.ap = m.optics.aperture_mechanisms.C2
        self.exposure = exposure
        self.I = None
        self.a = None
        self.nframes = 0
        self.okframes = []
        self.mag_changed = False

    def set_I(self, I, eps=0.004):
        if self.I is not None and abs(I - self.I) < 1e-12:
            return
        self.m.optics.intensity = float(I - eps)
        self.m.optics.intensity = float(I)
        self.I = float(I)

    def set_a(self, x, y):
        if self.a is not None and abs(x - self.a[0]) < 1e-13 and abs(y - self.a[1]) < 1e-13:
            return
        self.ap.position = Point(float(x), float(y))
        self.a = (float(x), float(y))

    def meas(self, I, tag=""):
        self.set_I(I)
        img = self.m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, self.exposure)
        self.nframes += 1
        f = _analyze(img.data)
        print("  [%s] I=%.4f a=(%.3f,%.3f)um -> %s c=(%+.4f,%+.4f) r=%.3f frac=%.3f" % (
            tag, I, self.a[0] * 1e6, self.a[1] * 1e6, f["status"], f["cx"], f["cy"], f["r"], f["frac"]))
        return f


def _pair_D(ctx, Is, Il, tag):
    a1 = ctx.meas(Is, tag + "-s")
    a2 = ctx.meas(Il, tag + "-l")
    if not (a1["ok"] and a2["ok"]) or abs(a2["r"] - a1["r"]) < 0.06:
        return None
    D = np.array([a2["cx"] - a1["cx"], a2["cy"] - a1["cy"]])
    return D, a1, a2


def _fast(ctx, x0, y0, Is, Il, Jd, blind_max, step_max, n_iter, one_shot_max):
    """Default-model path. Returns dict on success or (None, best_point) on failure."""
    J = np.array([[Jd, 0.0], [0.0, Jd]]) * 1e6  # hw per m
    ctx.set_a(x0, y0)
    r = _pair_D(ctx, Is, Il, "f0")
    if r is None:
        print("fast: default pair invalid at start -> fallback")
        return None, (x0, y0)
    D = r[0]
    a = np.array([x0, y0])
    best = (float(np.linalg.norm(D)), a.copy(), D.copy())
    D0n = best[0]
    print("fast: D0=(%+.5f,%+.5f) |D0|=%.5f" % (D[0], D[1], D0n))
    hist = [D0n]
    da0 = -np.linalg.solve(J, D)
    n0 = float(np.linalg.norm(da0))
    if n0 < one_shot_max:
        ctx.set_a(*(a + da0))
        print("fast: step %.3fum < %.1fum -> one-shot step (%+.3f,%+.3f)um" % (
            n0 * 1e6, one_shot_max * 1e6, da0[0] * 1e6, da0[1] * 1e6))
        return {"J": J, "a": a + da0, "best_norm": D0n, "iters": 1, "history": hist,
                "est_residual_m": 0.013 * n0, "one_shot": True}, None
    print("fast: step %.3fum >= one-shot limit -> verified iterations" % (n0 * 1e6))
    for it in range(1, n_iter + 1):
        da = -np.linalg.solve(J, D)
        est = float(np.linalg.norm(da))
        if it > 1 and est < blind_max:
            ctx.set_a(*(a + da))
            print("fast: est residual %.1fnm -> final blind step (%+.1f,%+.1f)nm" % (
                est * 1e9, da[0] * 1e9, da[1] * 1e9))
            return {"J": J, "a": a + da, "best_norm": best[0], "iters": it - 1,
                    "history": hist, "est_residual_m": 0.0, "one_shot": False}, None
        if est > step_max:
            da *= step_max / est
        a_new = a + da
        print("fast it%d: step (%+.3f,%+.3f)um" % (it, da[0] * 1e6, da[1] * 1e6))
        ctx.set_a(*a_new)
        r = _pair_D(ctx, Is, Il, "f%d" % it)
        if r is None:
            print("fast: invalid frame after step -> fallback from best point")
            ctx.set_a(*best[1])
            return None, tuple(best[1])
        D_new = r[0]
        nn = float(np.linalg.norm(D_new))
        hist.append(nn)
        print("  D=(%+.5f,%+.5f) |D|=%.5f" % (D_new[0], D_new[1], nn))
        prev_n = float(np.linalg.norm(D))
        if nn > 0.5 * prev_n and prev_n > 0.003:
            print("fast: poor progress (%.5f -> %.5f) -> fallback from best point" % (prev_n, nn))
            if nn < best[0]:
                best = (nn, a_new.copy(), D_new.copy())
            ctx.set_a(*best[1])
            return None, tuple(best[1])
        if float(np.linalg.norm(da)) > 0.05e-6:
            J = J + np.outer((D_new - D) - J @ da, da) / float(da @ da)
        a, D = a_new, D_new
        if nn < best[0]:
            best = (nn, a.copy(), D.copy())
    da = -np.linalg.solve(J, D)
    if float(np.linalg.norm(da)) < blind_max:
        ctx.set_a(*(a + da))
        return {"J": J, "a": a + da, "best_norm": best[0], "iters": n_iter,
                "history": hist, "est_residual_m": 0.0, "one_shot": False}, None
    ctx.set_a(*best[1])
    return None, tuple(best[1])


def _find_visible(ctx, I0):
    f = ctx.meas(I0, "find")
    if f["ok"]:
        return I0, f
    for d in (0.05, -0.05, 0.12, -0.12, 0.25, -0.25):
        I = I0 + d
        if I < 0.0:
            continue
        f = ctx.meas(I, "find")
        if f["ok"]:
            return I, f
    return None, None


def _choose_pair(ctx, Ia, fa, r_small, r_large, I0):
    ctx.okframes = [(Ia, fa)]
    cand = None
    best_dr = 0.0
    for d in (0.02, -0.02, 0.06, -0.06, 0.15, -0.15, 0.01, -0.01):
        Ib = Ia + d
        if Ib < 0.0:
            continue
        fb = ctx.meas(Ib, "slope")
        if fb["ok"]:
            ctx.okframes.append((Ib, fb))
            dr = abs(fb["r"] - fa["r"])
            if dr > best_dr:
                best_dr, cand = dr, (Ib, fb)
            if dr >= 0.03:
                break
    if cand is not None and best_dr >= 0.015:
        Ib, fb = cand
        g = (fb["r"] - fa["r"]) / (Ib - Ia)
        Ix = Ia - fa["r"] / g
        print("  radius model: g=%.3f hw/unit, Ix=%.4f" % (g, Ix))
        dcdI = np.array([fb["cx"] - fa["cx"], fb["cy"] - fa["cy"]]) / (Ib - Ia)
        ca = np.array([fa["cx"], fa["cy"]])

        def cpred(I):
            return ca + dcdI * (I - Ia)

        rl = r_large
        while rl > 0.2:
            Il = Ix + rl / g
            if abs(Il - I0) <= 0.4 and float(np.max(np.abs(cpred(Il)))) + rl < 0.88:
                break
            rl -= 0.02
        rs = r_small
        for attempt in range(3):
            Is = Ix + rs / g
            Il = Ix + rl / g
            if Is < 0 or Il < 0:
                break
            fs = ctx.meas(Is, "pair-s")
            if fs["ok"]:
                ctx.okframes.append((Is, fs))
            fl = ctx.meas(Il, "pair-l")
            if fl["ok"]:
                ctx.okframes.append((Il, fl))
            if fs["ok"] and fl["ok"] and abs(Il - Is) > 1e-4 and abs(fl["r"] - fs["r"]) >= 0.06:
                return Is, fs, Il, fl
            if not fl["ok"]:
                rl *= 0.7
            if not fs["ok"]:
                rs = min(rs + 0.08, 0.3)
            if fs["ok"] and fl["ok"]:
                rl = min(rl * 1.2, 0.7)
                rs = max(rs * 0.5, 0.05)
    if len(ctx.okframes) >= 2:
        fr = sorted(ctx.okframes, key=lambda t: t[1]["r"])
        (Is, fs), (Il, fl) = fr[0], fr[-1]
        if abs(fl["r"] - fs["r"]) >= 0.03 and abs(Il - Is) > 1e-4:
            print("  pair fallback from measured frames")
            return Is, fs, Il, fl
    return None


def _legacy(ctx, m, x0, y0, I0, mag0, out, probe_m, tol_m, max_iter, step_max_m, r_small, r_large):
    ctx.set_a(x0, y0)
    Ia, fa = _find_visible(ctx, I0)
    if Ia is None:
        mags = [v for v in m.optics.magnification.available_values
                if v.nominal < mag0.nominal and str(v.objective_lens_mode) != "LM"]
        mags.sort(key=lambda v: -v.nominal)
        for v in mags[1::2][:3]:
            print("no beam visible; trying mag %s" % v.nominal)
            m.optics.magnification.value = v
            ctx.mag_changed = True
            Ia, fa = _find_visible(ctx, I0)
            if Ia is not None:
                break
    if Ia is None:
        print("ERROR: no beam disc found")
        out.update(success=False, reason="no beam")
        return out
    pair = _choose_pair(ctx, Ia, fa, r_small, r_large, I0)
    if pair is None:
        print("ERROR: could not find intensity pair")
        out.update(success=False, reason="no intensity pair")
        return out
    Is, fs, Il, fl = pair
    print("pair: Is=%.4f (r=%.3f)  Il=%.4f (r=%.3f)" % (Is, fs["r"], Il, fl["r"]))

    def D_at(x, y, tag):
        ctx.set_a(x, y)
        a1 = ctx.meas(Is, tag + "-s")
        a2 = ctx.meas(Il, tag + "-l")
        if not (a1["ok"] and a2["ok"]):
            return None
        D = np.array([a2["cx"] - a1["cx"], a2["cy"] - a1["cy"]])
        return D, np.array([a2["cx"], a2["cy"]]), a2["r"]

    D0 = np.array([fl["cx"] - fs["cx"], fl["cy"] - fs["cy"]])
    cl0 = np.array([fl["cx"], fl["cy"]])
    rl = fl["r"]
    print("D0=(%+.4f,%+.4f) |D0|=%.4f" % (D0[0], D0[1], np.linalg.norm(D0)))
    p = probe_m
    cols, lcols = [], []
    for axis in (0, 1):
        for attempt in range(5):
            xa = x0 + (p if axis == 0 else 0.0)
            ya = y0 + (p if axis == 1 else 0.0)
            r = D_at(xa, ya, "probe%s" % "xy"[axis])
            if r is None:
                p *= 0.5
                print("  probe frame invalid -> p=%.2fum" % (p * 1e6))
                continue
            dD = r[0] - D0
            if np.linalg.norm(dD) < 0.01 and p < 40e-6:
                p *= 4.0
                print("  weak response |dD|=%.4f -> p=%.2fum" % (np.linalg.norm(dD), p * 1e6))
                continue
            cols.append(dD / p)
            lcols.append((r[1] - cl0) / p)
            print("  J col %s: (%+.4g,%+.4g) hw/um" % ("xy"[axis], dD[0] / p * 1e-6, dD[1] / p * 1e-6))
            break
        else:
            print("ERROR: calibration failed")
            ctx.set_a(x0, y0)
            out.update(success=False, reason="calibration failed")
            return out
    J = np.column_stack(cols)
    Jl = np.column_stack(lcols)
    sv = np.linalg.svd(J, compute_uv=False)
    tol_eff = max(tol_m, 1.2 * 5e-4 / max(sv[-1], 1e-30))
    print("J sv=(%.4g,%.4g) hw/um, tol_eff=%.1fnm" % (sv[0] * 1e-6, sv[-1] * 1e-6, tol_eff * 1e9))
    a_ref = np.array([x0, y0])
    D_ref, cl_ref = D0, cl0
    best_norm = float(np.linalg.norm(D0))
    step_max = step_max_m
    converged = False
    history = []
    it = 0
    for it in range(1, max_iter + 1):
        da = -np.linalg.solve(J, D_ref)
        est = float(np.linalg.norm(da))
        if est < tol_eff:
            converged = True
            ctx.set_a(*(a_ref + da))
            print("it%d: est residual %.1fnm < tol -> final blind step" % (it, est * 1e9))
            break
        if est > step_max:
            da *= step_max / est
        sc = 1.0
        for sc in (1.0, 0.7, 0.5, 0.35, 0.25):
            cp = cl_ref + Jl @ (da * sc)
            if float(np.max(np.abs(cp))) + rl < 0.95:
                break
        da = da * sc
        a_new = a_ref + da
        print("it%d: step (%+.3f,%+.3f)um (scale %.2f)" % (it, da[0] * 1e6, da[1] * 1e6, sc))
        r = D_at(a_new[0], a_new[1], "it%d" % it)
        if r is None:
            step_max = max(float(np.linalg.norm(da)) / 2.0, 0.2e-6)
            print("  invalid frame -> revert, step_max=%.2fum" % (step_max * 1e6))
            ctx.set_a(*a_ref)
            continue
        D_new, cl_new, _ = r
        nn = float(np.linalg.norm(D_new))
        history.append(nn)
        ndA = float(np.linalg.norm(da))
        if ndA > 0.05e-6:
            J = J + np.outer((D_new - D_ref) - J @ da, da) / float(da @ da)
            Jl = Jl + np.outer((cl_new - cl_ref) - Jl @ da, da) / float(da @ da)
        print("  D=(%+.5f,%+.5f) |D|=%.5f (best %.5f)" % (D_new[0], D_new[1], nn, best_norm))
        if nn < best_norm:
            best_norm = nn
            a_ref, D_ref, cl_ref = a_new, D_new, cl_new
            da2 = -np.linalg.solve(J, D_new)
            if float(np.linalg.norm(da2)) < tol_eff:
                converged = True
                ctx.set_a(*(a_new + da2))
                print("  final blind step (%+.1f,%+.1f)nm" % (da2[0] * 1e9, da2[1] * 1e9))
                break
        else:
            step_max = max(ndA / 2.0, 0.05e-6)
            print("  worse -> revert to best, step_max=%.3fum" % (step_max * 1e6))
            ctx.set_a(*a_ref)
    if not converged:
        da = -np.linalg.solve(J, D_ref)
        if float(np.linalg.norm(da)) < 1e-6:
            ctx.set_a(*(a_ref + da))
            print("max iterations: final blind step %.1fnm" % (np.linalg.norm(da) * 1e9))
        else:
            ctx.set_a(*a_ref)
            print("max iterations: staying at best point")
    out.update(success=True, mode="legacy", converged=converged, iterations=it,
               final_beam_shift_hw=best_norm, intensity_pair=[Is, Il],
               jacobian_hw_per_um=(J * 1e-6).tolist(), history_D=history)
    return out


def run(microscope, probe_m=2e-6, tol_m=1.5e-8, max_iter=6, step_max_m=100e-6,
        r_small=0.12, r_large=0.6, exposure_s=0.05, Is_def=0.4723, Il_def=0.4440,
        J_def_hw_per_um=-0.00659, blind_max_m=0.5e-6, fast_iter=4, one_shot_max_m=8e-6):
    t0 = time.time()
    m = microscope
    ctx = _Ctx(m, exposure_s)
    I0 = float(m.optics.intensity)
    p0 = ctx.ap.position
    x0, y0 = float(p0.x), float(p0.y)
    ctx.a = (x0, y0)
    mag0 = m.optics.magnification.value
    print("start: I0=%.4f C2=(%.3f,%.3f)um mag=%s" % (I0, x0 * 1e6, y0 * 1e6, mag0.nominal))
    out = {"initial_aperture_m": [x0, y0], "initial_intensity": I0}
    try:
        res, bp = _fast(ctx, x0, y0, Is_def, Il_def, J_def_hw_per_um, blind_max_m,
                        min(step_max_m, 40e-6), fast_iter, one_shot_max_m)
        if res is not None:
            out.update(success=True, mode="fast-oneshot" if res.get("one_shot") else "fast",
                       converged=True, iterations=res["iters"],
                       final_beam_shift_hw=res["best_norm"], intensity_pair=[Is_def, Il_def],
                       est_residual_m=res.get("est_residual_m", 0.0),
                       jacobian_hw_per_um=(res["J"] * 1e-6).tolist(), history_D=res["history"])
        else:
            print("running full calibration procedure from (%.3f,%.3f)um" % (bp[0] * 1e6, bp[1] * 1e6))
            _legacy(ctx, m, bp[0], bp[1], I0, mag0, out, probe_m, tol_m, max_iter, step_max_m,
                    r_small, r_large)
        fin = ctx.a
        out.update(final_aperture_m=[fin[0], fin[1]],
                   aperture_move_um=[(fin[0] - x0) * 1e6, (fin[1] - y0) * 1e6])
        print("final C2=(%.3f,%.3f)um moved (%+.3f,%+.3f)um mode=%s" % (
            fin[0] * 1e6, fin[1] * 1e6, (fin[0] - x0) * 1e6, (fin[1] - y0) * 1e6, out.get("mode")))
        return out
    finally:
        try:
            ctx.set_I(I0)
            m.optics.intensity = float(I0)
        except Exception as e:
            print("restore intensity failed: %s" % e)
        if ctx.mag_changed:
            try:
                m.optics.magnification.value = mag0
            except Exception as e:
                print("restore mag failed: %s" % e)
        out["frames"] = ctx.nframes
        out["elapsed_s"] = time.time() - t0
        print("frames=%d time=%.1fs" % (ctx.nframes, time.time() - t0))

```

## Current general lessons (all tasks, this microscope and API)

- (Built-in general lessons shipped with the factory, curated from the development runs of 2026-12-16 on the
  Titan twin. Task-independent; measurements in a run override them.)
- Frame cost: one BM_CETA camera frame takes about 1.5-2.5 s on the twin (up to ~4 s when the machine is busy).
  Size and exposure do not change it: 128 and 256 px requests still return 512x512 frames in the same time, and
  exposure 0.02-0.1 s costs the same; only 1024 px is slower (~3.5 s). Everything else (setting lenses, apertures,
  reading values) is ~0.02-0.07 s per call. Run time is therefore almost exactly frames x ~1.7 s; the score
  (success / (1 + seconds/300)) rewards fewer frames, never cheaper frames.
- Frame economy (measured on the first task: a working 11-frame skill was cut to 5 frames, 10/10 seeds, 2x faster):
  - Every frame must carry new information. Before keeping a frame that only guards against something (drift,
    a re-calibration), check in the logs whether that thing is ever large enough to matter.
  - Quantities that come out the same on every seed (instrument properties such as a lens crossover, slope or a
    Jacobian, as opposed to the seed's misalignment) can be built in as defaults and checked cheaply in the run,
    with the full measurement kept only as a fallback when the check disagrees.
  - Reuse the frames you already have: the first frame of a run often already fixes a quantity you would
    otherwise measure separately.
  - Convergence target: one measured correction plus one blind final step is often enough when the model is
    linear and the defaults are good.
- Mechanism positions such as `aperture_mechanisms.<name>.position` (Point in metres) are set exactly; no backlash
  was seen on the aperture.
- Noise vs drift: consecutive frames in one sweep agree to ~1e-4-3e-4 of the field half-width (hw), but frames at
  identical settings taken at different times or after different setting histories differ by ~3e-3-5e-3 hw. This
  is drift or hysteresis, not shot noise.
- Consequence for any differential measurement (signal = image at setting B minus image at setting A): a fixed
  measurement order (always A then B) turns drift or hysteresis into a constant bias. The controller then converges
  cleanly (tiny fit residual) to the wrong point. This was the hardest problem of the first task and cost 4-8
  iterations to find from scratch.
- Fixes that worked (confirmed on 17 seeds):
  - Approach every lens setting from the same side (e.g. write value + small offset, then the value), so the
    history is identical in every frame. This was the fix that mattered: with it, A1 and A2 of an A-B-A sequence
    agreed to ~1e-5 hw within a run (drift over a few seconds is negligible), and plain A-B pairs then worked
    equally well on 10 fresh seeds with fewer frames.
  - Symmetric A-B-A sequences (signal = f(B) - mean(f(A1), f(A2))) cancel linear drift and A2 - A1 reports it.
    Use them only if A2 - A1 is actually comparable to the signal; otherwise they cost a frame for nothing.
  - Cache the last written value and skip redundant writes.
- If the error stops shrinking across versions, suspect the measurement (order, drift, history, lever arm, image
  artefacts) before the controller or the image-analysis details. A better edge model (circle fit instead of a mask
  centroid) did not help when the real cause was drift.
- Robust lit-region analysis (beam disc or bright feature):
  - Gaussian-smooth the frame (sigma ~1) and take the background as the 1st percentile.
  - Set the plateau as the median of the >50 % region and the threshold at 15-20 % of the plateau.
  - Keep the largest blob and fill its holes.
  - Reject the frame if nothing is visible (max - bg < 0.5 max), the blob touches the edge, or it covers > 97 % of
    the frame. A clipped region biases the centroid.
  - Report positions in hw units with y up (x right, field -1..1).
- Jacobians: do not assume a sign or scale you have not measured. Either calibrate at run time from probe steps,
  or, if the logs show it is the same on every seed, use it as a default and calibrate only when a step
  makes poor progress. Refine with Broyden rank-1 updates after each real move (only for moves well above the
  noise), limit each step, keep the best point, and revert with a halved step limit on failure or worsening.
- When the estimated residual is far below the success tolerance, a final step without re-measuring saves a full
  measurement.
- Restore any beam settings you changed (e.g. intensity) at the end.
- Print measured values for each frame and iteration; the log is the main source of diagnosis.

## Current lessons for `center_c2_aperture`

(none yet)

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
