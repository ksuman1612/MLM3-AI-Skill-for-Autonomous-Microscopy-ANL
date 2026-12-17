"""Run one skill on seeds with the official prepare / check, recording every image with its ground truth as evidence.
Tasks that the official bench does not have (CUSTOM) bring their own prepare / check, written the same way."""
import _thread
import importlib.util
import json
import math
import sys
import threading
import time
import traceback
import warnings

import numpy as np

warnings.filterwarnings("ignore")


def prepare_stress(m, skills, case, task):
    """A start harder than the official one. Autofocus: another specimen, or a view parked on a hole in the film. Without a
    specimen: the task's own start, with the height error pushed by z_offset_um (tilt backlash is set on the twin itself)."""
    if "specimen" not in case:
        params, truth = prepare(m, skills, task, case["seed"])
        if case.get("z_offset_um"):
            from autoscript_tem_microscope_client.structures import StagePosition
            m.specimen.stage.absolute_move(StagePosition(z=m.specimen.stage.position.z + case["z_offset_um"] * 1e-6))
            truth["start_um"] = skills.metrics(m)["eucentricZ_um"]
        return params, truth
    seed, name = case["seed"], case["specimen"]
    rng = skills._base(m, "Au_on_holey_carbon" if name == "hole" else name, seed, 200_000)
    lens, true = m.optics.focusing.tem, lambda: skills.metrics(m)["defocus_nm"]
    if name == "hole":
        from autoscript_tem_microscope_client.enumerations import CameraType
        from autoscript_tem_microscope_client.structures import StagePosition
        for _ in range(80):                                          # in vacuum a defocused image holds only shot noise
            m.specimen.stage.absolute_move(StagePosition(x=rng.uniform(-6e-6, 6e-6), y=rng.uniform(-6e-6, 6e-6)))
            lens.defocus = lens.defocus + (3000.0 - true()) * 1e-9
            im = np.asarray(m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, 0.2).data, float)
            if im.mean() > 1000 and im.std() / im.mean() < 0.028:
                break
        else:
            raise RuntimeError("no hole found for seed %d" % seed)
    lens.defocus = lens.defocus + (float(rng.uniform(500, 3000) * rng.choice([-1, 1])) - true()) * 1e-9
    return {}, {}


PERFECT = dict(f=0, ap=0, tau=0, bs=0, z0=0, cax=0, gun=0, creep=0, settleV=0, walk=0, therm=dict(amp=0, tau=180), hyst=0,
               htDrift=0, gunDrift=0)                         # the twin's "perfect" column, as a custom misalignment level


def prepare_objective_astigmatism(m, skills, seed):
    """Two-fold objective astigmatism of 36 to 360 nm (seeded size and direction), everything else aligned. The stigmator
    setting with no astigmatism is hidden and differs per seed, so returning the stigmator to a fixed reading cannot pass.
    The true defocus starts within +-300 nm of focus, at 200 kx, on Au on holey carbon (amorphous film in most views)."""
    import json
    cfg = skills._cfg(m)
    skills._base(m, "Au_on_holey_carbon", seed, 200_000)
    cfg.get_value("twin.randomize=%d" % seed)                       # seeds the direction and base size (18-45 nm)
    rng = np.random.default_rng([seed, 1717])
    cfg.get_value("twin.state=" + json.dumps({"level": "custom", "mis": dict(PERFECT, os=float(rng.uniform(2, 8)))}))
    lens = m.optics.focusing.tem
    lens.defocus = lens.defocus + (float(rng.uniform(-300, 300)) - skills.metrics(m)["defocus_nm"]) * 1e-9
    return {}, {"start_nm": skills.metrics(m)["objStig_nm"]}


def check_objective_astigmatism(m, skills, params, truth, result):
    e = skills.metrics(m)["objStig_nm"]
    return e < 5.0, {"start_nm": truth["start_nm"], "end_nm": e}


CUSTOM = {"objective_astigmatism": (prepare_objective_astigmatism, check_objective_astigmatism)}


def prepare(m, skills, task, seed):
    return CUSTOM[task][0](m, skills, seed) if task in CUSTOM else skills.prepare(m, task, seed)


def check(m, skills, task, params, truth, result):
    return CUSTOM[task][1](m, skills, params, truth, result) if task in CUSTOM else skills.check(m, task, params, truth, result)


def particle_truth(skills, task, params, truth, out, n=14):
    """Find / count tasks: true particles next to the start or region centre, and what became of the skill's own positions."""
    ox, oy = truth.get("offset_nm", (0.0, 0.0))                       # as the official check: true = stage reading + offset
    if task == "find_particles":
        (cx, cy), lo, hi = truth["centre_nm"], params["size_nm"], params["aspect"]
        ps = [p for p in skills._particles("MgO_Au_ZnO_powder", cx + ox - 3000, cy + oy - 3000, cx + ox + 3000, cy + oy + 3000)
              if lo[0] <= p["equivalent_diameter_nm"] <= lo[1] and hi[0] <= skills._aspect(p) <= hi[1]]
    elif task == "raster_count":
        x0, y0, x1, y1 = params["region_nm"]
        cx, cy, ps = (x0 + x1) / 2, (y0 + y1) / 2, skills._particles("Au_on_holey_carbon", x0 + ox, y0 + oy, x1 + ox, y1 + oy)
    else:
        return None
    ps = [dict(p, x_nm=p["x_nm"] - ox, y_nm=p["y_nm"] - oy) for p in ps]   # shown to the LLM in the frame its skill sees

    def row(p):
        return [round(p["x_nm"]), round(p["y_nm"]), round(p["equivalent_diameter_nm"], 1), round(skills._aspect(p), 1)]
    near = sorted(ps, key=lambda p: math.hypot(p["x_nm"] - cx, p["y_nm"] - cy))[:n]
    res = {"centre_nm": [round(cx), round(cy)], "true_count": len(ps), "nearest_to_centre [x, y, equivalent diameter, aspect]": [row(p) for p in near]}
    found = out.get("positions_nm") if isinstance(out, dict) else None
    if found and ps:
        d = []
        for x, y in list(found)[:400]:
            p = min(ps, key=lambda p: math.hypot(p["x_nm"] - x, p["y_nm"] - y))
            d.append([round(float(x)), round(float(y)), round(p["x_nm"] - float(x)), round(p["y_nm"] - float(y))])
        d.sort(key=lambda v: math.hypot(v[2], v[3]))
        res["found, with the step to the nearest true particle [x, y, dx, dy], best and worst"] = d[:8] + d[-6:]
    return res


def run(path, task, seeds, port, limit, names):
    from mlm3 import skills
    spec = importlib.util.spec_from_file_location("candidate", path)
    runs, load_error, mod = [], None, importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(mod)
    except Exception:
        load_error = traceback.format_exc(limit=-2)
    for case in seeds if not load_error else []:                     # a case is an official seed, or a dict for stress
        m = skills.connect(port)
        stress = isinstance(case, dict)
        seed = case["seed"] if stress else case
        if stress and hasattr(type(m.acquisition), "_factory_original"):
            type(m.acquisition).acquire_camera_image = type(m.acquisition)._factory_original
        params, truth = prepare_stress(m, skills, case, task) if stress else prepare(m, skills, task, seed)
        trace, camera = [], type(m.acquisition)                       # instances are read-only, so hook the class
        acquire = getattr(camera, "_factory_original", None) or camera.acquire_camera_image
        camera._factory_original = acquire
        harness = [0.0]                                               # seconds of the factory's own readings, not the skill's time

        def spy(self, *a, trace=trace, m=m, acquire=acquire, harness=harness, **k):
            r = acquire(self, *a, **k)
            t0 = time.time()
            q, im, p = skills.metrics(m), np.asarray(r.data, float), m.specimen.stage.position
            trace.append(dict({n: None if q.get(n) is None else round(q[n], 3) for n in names}, size=im.shape[0],
                              lens_nm=round(m.optics.focusing.tem.defocus * 1e9), stage_xy_um=[round(p.x * 1e6, 2), round(p.y * 1e6, 2)], mean=round(im.mean(), 1), contrast=round(im.std() / max(im.mean(), 1e-9), 4)))
            if task in ("find_particles", "raster_count"):            # the stage reading hides an error of every move
                c = json.loads(skills._cfg(m).get_value("twin.mtruth"))["last"]["centre_nm"]
                trace[-1]["true_view_centre_minus_stage_reading_nm"] = [round(c[0] - p.x * 1e9), round(c[1] - p.y * 1e9)]
            harness[0] += time.time() - t0
            return r

        camera.acquire_camera_image = spy
        start = {n: skills.metrics(m).get(n) for n in names}
        out, err, t, done = {}, None, time.time(), threading.Event()

        def watchdog(t=t, harness=harness, done=done):               # the time limit, harness time excluded; signal.alarm does not exist on Windows
            while not done.wait(0.1):
                if time.time() - t - harness[0] > limit:
                    return _thread.interrupt_main()

        threading.Thread(target=watchdog, daemon=True).start()
        try:
            out = mod.run(m, **params)
        except KeyboardInterrupt:                                    # raised by the watchdog
            err = "TooSlow: time limit reached\n" + traceback.format_exc(limit=-3)
        except Exception:
            err = traceback.format_exc(limit=-3)
        finally:
            done.set()
        dt = time.time() - t - harness[0]                            # after Tugba Isik's raster count factory
        if err and "TooSlow" in err:
            m = skills.connect(port)
        ok, det = check(m, skills, task, params, truth, out if isinstance(out, dict) else {})
        label = (seed if not stress else "%s on %s" % (seed, case["specimen"]) if "specimen" in case else
                 "%s, %s" % (seed, ", ".join("%s %s" % kv for kv in case.items() if kv[0] != "seed")))
        runs.append({"seed": label, "ok": bool(ok), "seconds": round(dt, 2), "params": params, "start": start, "check": det,
                     "returned": out, "error": err, "images": trace,
                     "harness_seconds": round(harness[0], 2)})
        try:
            runs[-1]["particles"] = particle_truth(skills, task, params, truth, out)
        except Exception as e:                                       # malformed output of a skill must not stop the evaluation
            runs[-1]["particles"] = "not available: %r" % e
    rate = float(np.mean([r["ok"] for r in runs])) if runs else 0.0
    sec = float(np.mean([r["seconds"] for r in runs])) if runs else 0.0
    return {"rate": rate, "mean_seconds": sec, "score": rate / (1 + sec / 300), "load_error": load_error, "runs": runs}


if __name__ == "__main__":
    a = json.loads(sys.argv[1])
    json.dump(run(a["path"], a["task"], a["seeds"], a["port"], a["limit"], a["names"]), open(a["out"], "w", encoding="utf-8"), indent=1, default=str)
