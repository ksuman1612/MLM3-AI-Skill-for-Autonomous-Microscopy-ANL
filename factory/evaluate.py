"""Run one skill on seeds with the official prepare / check, recording every image with its ground truth as evidence.
Tasks that the official bench does not have (CUSTOM) bring their own prepare / check, written the same way."""
import importlib.util
import json
import signal
import sys
import time
import traceback
import warnings

import numpy as np

warnings.filterwarnings("ignore")


class TooSlow(Exception):
    pass


def _alarm(*_):
    raise TooSlow("time limit reached")


def decouple_lens(m, skills, seed):
    """Autofocus only: the official start leaves the lens reading equal to the true defocus within a few nm, so setting it to
    zero would pass without looking at an image. A hidden height change breaks that link and keeps the true start defocus."""
    from autoscript_tem_microscope_client.structures import StagePosition
    lens, start = m.optics.focusing.tem, skills.metrics(m)["defocus_nm"]
    m.specimen.stage.absolute_move(StagePosition(z=float(np.random.default_rng([seed, 313]).uniform(-4e-6, 4e-6))))
    lens.defocus = lens.defocus + (start - skills.metrics(m)["defocus_nm"]) * 1e-9


def prepare_stress(m, skills, case):
    """Autofocus outside the official start: another specimen, or a view parked on a hole in the film."""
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


def run(path, task, seeds, port, limit, names):
    from mlm3 import skills
    spec = importlib.util.spec_from_file_location("candidate", path)
    runs, load_error, mod = [], None, importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(mod)
    except Exception:
        load_error = traceback.format_exc(limit=-2)
    signal.signal(signal.SIGALRM, _alarm)
    for case in seeds if not load_error else []:                     # a case is an official seed, or {seed, specimen} for stress
        m = skills.connect(port)
        stress = isinstance(case, dict)
        seed = case["seed"] if stress else case
        if stress and hasattr(type(m.acquisition), "_factory_original"):
            type(m.acquisition).acquire_camera_image = type(m.acquisition)._factory_original
        params, truth = prepare_stress(m, skills, case) if stress else prepare(m, skills, task, seed)
        if task == "tem_autofocus":
            decouple_lens(m, skills, seed)
        trace, camera = [], type(m.acquisition)                       # instances are read-only, so hook the class
        acquire = getattr(camera, "_factory_original", None) or camera.acquire_camera_image
        camera._factory_original = acquire

        def spy(self, *a, trace=trace, m=m, acquire=acquire, **k):
            r = acquire(self, *a, **k)
            q, im, p = skills.metrics(m), np.asarray(r.data, float), m.specimen.stage.position
            trace.append(dict({n: None if q.get(n) is None else round(q[n], 3) for n in names}, size=im.shape[0],
                              lens_nm=round(m.optics.focusing.tem.defocus * 1e9), stage_xy_um=[round(p.x * 1e6, 2), round(p.y * 1e6, 2)], mean=round(im.mean(), 1), contrast=round(im.std() / max(im.mean(), 1e-9), 4)))
            return r

        camera.acquire_camera_image = spy
        start = {n: skills.metrics(m).get(n) for n in names}
        out, err, t = {}, None, time.time()
        signal.alarm(int(limit))
        try:
            out = mod.run(m, **params)
        except Exception:
            err = traceback.format_exc(limit=-3)
        finally:
            signal.alarm(0)
        dt = time.time() - t
        if err and "TooSlow" in err:
            m = skills.connect(port)
        ok, det = check(m, skills, task, params, truth, out if isinstance(out, dict) else {})
        runs.append({"seed": "%s on %s" % (seed, case["specimen"]) if stress else seed, "ok": bool(ok), "seconds": round(dt, 2), "params": params, "start": start, "check": det,
                     "returned": out, "error": err, "images": trace})
    rate = float(np.mean([r["ok"] for r in runs])) if runs else 0.0
    sec = float(np.mean([r["seconds"] for r in runs])) if runs else 0.0
    return {"rate": rate, "mean_seconds": sec, "score": rate / (1 + sec / 300), "load_error": load_error, "runs": runs}


if __name__ == "__main__":
    a = json.loads(sys.argv[1])
    json.dump(run(a["path"], a["task"], a["seeds"], a["port"], a["limit"], a["names"]), open(a["out"], "w"), indent=1, default=str)
