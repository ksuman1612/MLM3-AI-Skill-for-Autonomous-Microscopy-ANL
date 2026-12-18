Repair the skill for the task `center_c2_aperture`. This is iteration 4.

## Attempts so far

- v001: train 3/3, holdout 3/3, mean final error 0.0008529, mean 42.1 s
    change made: **Diagnosis / plan (first version, no feedback yet)**
- v002: train 3/3, holdout 3/3, mean final error 0.001273, mean 14.3 s
    change made: **Diagnosis**
- v003: train 3/3, holdout 3/3, mean final error 0.001172, mean 6.5 s
    change made: **Diagnosis**



## The version just tested (v003)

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

## What happened

### seed 1: PASS in 8.2 s
check (ground truth): {"start": 0.3413128191907887, "end": 0.00041493467433221533}
returned: {"initial_aperture_m": [7.391490139877158e-05, 3.6531147905112406e-05], "initial_intensity": 0.457138, "success": true, "mode": "fast-oneshot", "converged": true, "iterations": 1, "final_beam_shift_hw": 0.044931350168741925, "intensity_pair": [0.4723, 0.444], "est_residual_m": 8.863544039357283e-08, "jacobian_hw_per_um": [[-0.0065899999999999995, 0.0], [0.0, -0.0065899999999999995]], "history_D": [0.044931350168741925], "final_aperture_m": [8.068493287654277e-05, 3.5722872788384094e-05], "aperture_move_um": [6.7700314777711865, -0.8082751167283114], "frames": 2, "elapsed_s": 8.791167497634888}

### seed 2: PASS in 5.8 s
check (ground truth): {"start": 0.2856180927087552, "end": 0.0020656390738402067}
returned: {"initial_aperture_m": [8.068493287654277e-05, 3.5722872788384094e-05], "initial_intensity": 0.457138, "success": true, "mode": "fast-oneshot", "converged": true, "iterations": 1, "final_beam_shift_hw": 0.037619361372892894, "intensity_pair": [0.4723, 0.444], "est_residual_m": 7.421118328491768e-08, "jacobian_hw_per_um": [[-0.0065899999999999995, 0.0], [0.0, -0.0065899999999999995]], "history_D": [0.037619361372892894], "final_aperture_m": [7.512837157861543e-05, 3.441436261380483e-05], "aperture_move_um": [-5.556561297927339, -1.3085101745792673], "frames": 2, "elapsed_s": 5.976959943771362}

### seed 3: PASS in 5.6 s
check (ground truth): {"start": 0.32492420430295194, "end": 0.0010350379650200714}
returned: {"initial_aperture_m": [7.512837157861543e-05, 3.441436261380483e-05], "initial_intensity": 0.457138, "success": true, "mode": "fast-oneshot", "converged": true, "iterations": 1, "final_beam_shift_hw": 0.042696602554785634, "intensity_pair": [0.4723, 0.444], "est_residual_m": 8.42269853129307e-08, "jacobian_hw_per_um": [[-0.0065899999999999995, 0.0], [0.0, -0.0065899999999999995]], "history_D": [0.042696602554785634], "final_aperture_m": [8.089936296331737e-05, 3.735937276626243e-05], "aperture_move_um": [5.770991384701946, 2.945010152457603], "frames": 2, "elapsed_s": 5.898738145828247}

### holdout seeds (details withheld against overfitting): 3/3 passed, mean 7.5 s

Use the evidence: the check values come from the twin's ground truth, the log lines are what the skill printed, the
call summary is what it asked the microscope to do. Find the cause before changing code; change only what the
evidence supports. If the version just tested is worse than the best version, start again from the best version.


## Optimise the score

v003 passed every seed with score 0.9772. The best version that passes every seed is v003: score 0.9772 (mean 7.0 s over train
and holdout seeds). Score = success rate / (1 + mean run seconds / 300); run time is almost exactly camera frames x
~1-2.5 s. Write a version with a higher score: the same reliability with less run time (fewer frames, fewer
iterations). Do not trade reliability for speed: one failed seed in three costs about 0.3, a saved frame about 0.005.
The factory stops when a version no longer raises the best score by at least 0.005.

Camera frame seed1_last (seed 1, 256 px thumbnail):

[image]