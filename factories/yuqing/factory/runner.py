"""Run one skill on one seed in its own process (so a crash or hang cannot stop the factory) and print one JSON line:
the bench's own prepare / run / check from mlm3.skills, plus ground-truth diagnostics for the repair prompt.

    python -m factory.runner --task tem_autofocus --seed 1 --skill path/to/tem_autofocus.py [--perturb-z-um 2.1]
"""
from __future__ import annotations

import argparse
import atexit
import base64
import os
import importlib.util
import json
import math
import numpy as np
import subprocess
import sys
import tempfile
import time
import traceback
from pathlib import Path

from . import DEFAULT_PORT, ROOT, twin_port  # noqa: F401  (ROOT puts mlm3 on sys.path, sets EDMORE)
from .proxy import Proxy, Recorder
from .tasks import TASKS
from . import evaluations as ev_mod
from .evaluations import EVAL


def pid_alive(pid):
    if os.name == "nt":
        out = subprocess.run(["tasklist", "/FI", "PID eq %d" % pid, "/NH"], capture_output=True, text=True).stdout
        return str(pid) in out
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def twin_lock(port, poll_s=1.0):
    """One twin client at a time: two runs at once corrupt each other's state. The lock is a file created
    exclusively under the system temp folder (no fcntl, so Windows works too) holding this process's pid, removed
    when the process exits. A lock whose pid no longer runs is from a crashed run and is taken over, which is what
    flock used to do for free. The wait is not counted in the run's time."""
    path = Path(os.environ.get("FACTORY_TWIN_LOCK")
                or Path(tempfile.gettempdir()) / ("factory_twin_%d.lock" % port))
    while True:
        try:
            fd = os.open(str(path), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            try:
                holder = int(path.read_text(encoding="utf-8").strip() or -1)
            except (OSError, ValueError):
                holder = -1
            if holder == -1 or not pid_alive(holder):
                sys.stderr.write("taking over the twin lock %s of pid %d, which no longer runs\n" % (path, holder))
                path.unlink(missing_ok=True)
            else:
                time.sleep(poll_s)
            continue
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            f.write(str(os.getpid()))
        atexit.register(path.unlink, missing_ok=True)
        return path


def load(path):
    spec = importlib.util.spec_from_file_location("skill_" + Path(path).stem, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


OBJ_KEYS = ("id", "population", "material", "shape", "x_nm", "y_nm", "size_nm", "equivalent_diameter_nm")


def frame_hook(m, skills, keep=None):
    """Ground truth at each acquisition (harness only, never visible to the skill). keep: list that receives, per
    frame, the image and the twin's own truth for that frame (label map, instance map, objects in view), for offline
    development and the operator's checking plot."""
    def hook(path, img):
        mt = skills.metrics(m)
        p = m.specimen.stage.position
        d = {"true_defocus_nm": round(mt.get("defocus_nm", float("nan")), 1),
             "set_defocus_nm": round(m.optics.focusing.tem.defocus * 1e9, 1),
             "eucentric_err_um": round(mt.get("eucentricZ_um", float("nan")), 3),
             "c2": mt.get("c2Aperture"),
             "stage_nm": [round(p.x * 1e9, 1), round(p.y * 1e9, 1)], "z_um": round(p.z * 1e6, 3),
             "tilt_deg": round(math.degrees(p.a or 0.0), 2), "mag": m.optics.magnification.value.nominal}
        try:
            d["shape"] = list(img.data.shape)
            d["pixel_nm"] = img.metadata.binary_result.pixel_size.x * 1e9
        except Exception:
            pass
        try:   # how the frame is lit: fraction of pixels above 20 % of the 99th percentile (1.0 = fully lit, a small
            # converged spot gives a few %), median counts
            a = np.asarray(img.data, dtype=float)
            d["lit_frac"] = round(float((a > 0.2 * np.percentile(a, 99)).mean()), 3)
            d["median_counts"] = round(float(np.median(a)), 1)
        except Exception:
            pass
        d["intensity"] = round(float(m.optics.intensity), 3)
        tr = None
        try:   # the specimen point the twin actually imaged at the frame centre, and what was in view
            tr = json.loads(skills._cfg(m).get_value("twin.mtruth"))
            d["view_nm"] = [round(v, 1) for v in tr["last"]["centre_nm"]]
            d["n_objects_in_view"] = {k: len(v) for k, v in (tr["last"].get("objects") or {}).items()}
        except Exception:
            pass
        if keep is not None:
            item = {"image": np.asarray(img.data), "info": dict(d)}
            try:
                n = int(tr["n"])
                item["labels"] = np.frombuffer(base64.b64decode(tr["labels"]), np.uint8).reshape(n, n)
                item["instance"] = np.frombuffer(base64.b64decode(tr["instance"]), np.int32).reshape(n, n)
                item["label_names"] = tr.get("names")
                item["objects"] = [{k: o.get(k) for k in OBJ_KEYS if k in o}
                                   for o in (tr["last"].get("objects") or {}).get("particles", [])]
            except Exception:
                pass
            keep.append(item)
        return d
    return hook


def save_frames(path, kept, extra):
    """One .npz: images (N, h, w), per-frame info (JSON), the twin's truth per frame (label map, instance map: the
    particle id at each pixel, objects in view with sizes) and the run's result, for offline analysis."""
    arr = {}
    for i, it in enumerate(kept):
        arr["image_%03d" % i] = it["image"]
        if "labels" in it:
            arr["labels_%03d" % i] = it["labels"]
            arr["instance_%03d" % i] = it["instance"]
    arr["frames"] = json.dumps([dict(it["info"], objects=it.get("objects", []), label_names=it.get("label_names"))
                                for it in kept], default=float)
    arr["run"] = json.dumps(extra, default=float)
    np.savez_compressed(path, **arr)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--task", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--skill", required=True)
    ap.add_argument("--perturb-z-um", type=float, default=0.0)
    ap.add_argument("--params", default="{}", help="JSON overrides of the skill's own defaults (tuning)")
    ap.add_argument("--save", default=None, help="save frames + per-frame truth to this .npz")
    ap.add_argument("--no-check", action="store_true", help="probe: run the file, report, do not score")
    ap.add_argument("--port", type=int, default=twin_port(),
                    help="twin port (default %d, or FACTORY_TWIN_PORT; `factory run --port` sets it for a whole run)"
                         % DEFAULT_PORT)
    ap.add_argument("--vary-state", action="store_true",
                    help="before the start, redraw the hidden column (seeded) and put the specimen a seeded 0-20 um "
                         "off eucentric height, so a skill is not tested on one inherited column state only")
    ap.add_argument("--bench-sequence", action="store_true",
                    help="exactly the bench's path: no harness start state, no z perturbation, no state redraw; the "
                         "bench's prepare runs on whatever the previous run on this twin left (seeds in a row inherit "
                         "each other's end state, failures included, as on the organisers' bench)")
    ap.add_argument("--vary-z-um", type=float, default=20.0,
                    help="with --vary-state: the specimen is put a seeded uniform(-L, L) um off eucentric height")
    a = ap.parse_args(argv)

    twin_lock(a.port)

    from autoscript_tem_microscope_client.structures import StagePosition
    from mlm3 import skills
    t_start = time.time()
    task, ev = TASKS[a.task], EVAL.get(a.task, {})
    m = skills.connect(a.port)
    if a.bench_sequence:
        a.perturb_z_um, a.vary_state = 0.0, False
    if a.perturb_z_um:
        m.specimen.stage.absolute_move(StagePosition(z=a.perturb_z_um * 1e-6))
    # the state the bench leaves before this seed, THEN the bench's own prepare (as on the bench: prepare runs on
    # whatever the previous run left). Before 2026-12-17 this ran after prepare, which re-centred the C2 aperture on
    # the previous seed's column after prepare had misaligned it: every center_c2_aperture start was already centred.
    if a.vary_state:   # task-agnostic: every task, every seed (its own prepare may redraw the column again)
        rng = np.random.default_rng(a.seed + 7000)
        skills._cfg(m).get_value("twin.randomize=%d" % (a.seed + 7000))
        m.specimen.stage.absolute_move(StagePosition(z=0.0))
        target = float(rng.uniform(-a.vary_z_um, a.vary_z_um))
        m.specimen.stage.absolute_move(StagePosition(z=(target - skills.metrics(m)["eucentricZ_um"]) * 1e-6))
    if ev.get("start") and not a.bench_sequence:
        ev["start"](m, skills, a.task, a.seed)
    params, truth = skills.prepare(m, a.task, a.seed)
    # void-start guard (any task): if the check already passes before the skill does anything, the test proves
    # nothing; report it as a harness error instead of a pass.
    # bench-sequence: no void, as on the bench the skill runs and is scored; the case is only flagged.
    pre_ok = False
    if not a.no_check:
        pre_ok, pre_det = skills.check(m, a.task, params, truth, {})
        if pre_ok and not a.bench_sequence:
            sys.stdout.write("\n@@RESULT@@" + json.dumps(dict(
                task=a.task, seed=a.seed, ok=False, seconds=0.0, twin_seconds=round(time.time() - t_start, 1),
                void_start=True, details=pre_det,
                error="harness: the start state already passes the check before the skill runs (void test)"),
                default=float) + "\n")
            return
    hidden = hidden_start = None
    ref = {}
    at_reference = None
    if ev.get("answer_frame"):
        hidden_start = ev_mod.hidden_stage_offset(m, skills)

        def at_reference():   # the skill's answer frame: stage reading just before its first x/y move
            mt = skills.metrics(m)
            ref["state"] = {"eucentricZ_um": round(mt["eucentricZ_um"], 3), "defocus_nm": round(mt["defocus_nm"], 1)}
            ref["hidden"] = ev_mod.hidden_stage_offset(m, skills)
            ref["t"] = round(time.time() - t0, 1)
    start = skills.metrics(m)
    save_path = a.save or os.environ.get("FACTORY_SAVE_FRAMES")
    kept = [] if save_path else None
    rec = Recorder(block_change=task["block"], allow_tilt=task["allow_tilt"], on_frame=frame_hook(m, skills, kept),
                   on_first_xy_move=at_reference, stage=m.specimen.stage)
    err, out = None, {}
    t0 = time.time()
    try:
        mod = load(a.skill)
        out = mod.run(Proxy(m, rec), **params, **json.loads(a.params))
    except Exception:
        tb = traceback.format_exc().strip().splitlines()
        err = "\n".join(tb[-8:])
    run_s = time.time() - t0 - rec.hook_seconds
    if hidden_start is not None:
        hidden = ref.get("hidden") or hidden_start   # no x/y move at all: the start state is the reference
    cparams, ctruth, cout = params, truth, out
    if hidden is not None and ev.get("adjust"):
        cparams, ctruth, cout = ev["adjust"](params, truth, out, hidden)
    ok, det = (None, {}) if a.no_check else skills.check(m, a.task, cparams, ctruth, cout)
    if hidden is not None and ev.get("adjust") and not a.no_check:
        # the organisers' check exactly as written (no hidden-offset correction), logged next to the corrected one
        b_ok, b_det = skills.check(m, a.task, params, truth, out)
        det["organisers_check"] = dict(b_det, ok=bool(b_ok))
    if hidden is not None:
        det["hidden_stage_offset_nm"] = [round(hidden[0], 1), round(hidden[1], 1)]
        det["reference_state"] = ref.get("state")
    frames = [e["info"] for e in rec.events if e["kind"] == "frame"]
    res = dict(task=a.task, seed=a.seed, ok=bool(ok), seconds=round(run_s, 1), error=err, params=params,
               details=det, frames=rec.frames, moves=rec.moves, sets=rec.sets, perturb_z_um=a.perturb_z_um,
               start={"defocus_nm": start.get("defocus_nm"), "eucentricZ_um": start.get("eucentricZ_um"),
                      "c2Aperture": start.get("c2Aperture")},
               trace=frames[:int(os.environ.get("FACTORY_TRACE_N", "80"))])
    if pre_ok:
        res["start_already_passing"] = True
    if isinstance(out, dict):   # what the skill returned (its own diagnostics included), kept short
        res["returned"] = json.loads(json.dumps(out, default=lambda v: repr(v)[:80]))
    if hidden is not None:      # true frame centre in the skill's answer frame, comparable with stage_nm
        for f in res["trace"]:
            if f.get("view_nm"):
                f["true_centre_nm"] = [round(f["view_nm"][0] - hidden[0], 1), round(f["view_nm"][1] - hidden[1], 1)]
    if ev.get("diagnose") and not a.no_check:
        try:
            res["diagnostics"] = ev["diagnose"](skills, cparams, ctruth, cout, frames)
        except Exception as ex:
            res["diagnostics"] = {"error": repr(ex)}
    if save_path and kept:
        save_frames(save_path, kept, dict(params=params, returned=res.get("returned"), details=det,
                                          hidden_stage_offset_nm=hidden, task=a.task, seed=a.seed))
        res["saved"] = save_path
    if not a.bench_sequence:   # bench-sequence: the next seed inherits this run's height, as on the bench
        try:
            m.specimen.stage.absolute_move(StagePosition(z=0.0))
        except Exception:
            pass
    res["twin_seconds"] = round(time.time() - t_start, 1)
    sys.stdout.write("\n@@RESULT@@" + json.dumps(res, default=float) + "\n")


if __name__ == "__main__":
    main()
