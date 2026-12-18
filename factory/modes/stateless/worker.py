"""One seed in its own process: prepare the twin, run the skill through the call tracer, check with ground truth.

    python -m factory.modes.stateless.worker --skill path.py --task center_c2_aperture --seed 1 --out dir --port N

Writes <out>/seed<N>.json (and seed<N>_first.png / _last.png thumbnails). A separate process gives a hard timeout and
keeps a crashing or hanging skill away from the factory.

Suman Kumari's worker, moved into factory/modes/stateless/.
"""
from __future__ import annotations

import argparse
import contextlib
import importlib.util
import io
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))      # the repository root, so `factory` imports

from factory.modes.stateless.tracer import Traced, Tracer  # noqa: E402


def _jsonable(x, depth=0):
    if depth > 4:
        return repr(x)[:200]
    if isinstance(x, dict):
        return {str(k): _jsonable(v, depth + 1) for k, v in list(x.items())[:50]}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v, depth + 1) for v in list(x)[:200]]
    if isinstance(x, np.ndarray):
        return x.tolist() if x.size <= 200 else f"ndarray{x.shape}"
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    if isinstance(x, (str, int, float, bool)) or x is None:
        return x
    return repr(x)[:200]


def _thumb(a, path, size=256):
    from PIL import Image
    a = np.asarray(a, float)
    lo, hi = np.percentile(a, (1, 99.5))
    a = np.clip((a - lo) / max(hi - lo, 1e-9), 0, 1)
    Image.fromarray((a * 255).astype(np.uint8)).resize((size, size)).save(path)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--skill", required=True)
    ap.add_argument("--task", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--port", type=int, required=True)
    ap.add_argument("--stress", help="JSON stress case for factory.evaluate.prepare_stress, e.g. {\"seed\": 1, \"specimen\": \"hole\"}")
    ap.add_argument("--label", help="file name stem of the outputs; default seed<N>")
    ap.add_argument("--watch", help='JSON {"metric": ..., "after_set": [path suffixes]}: ground truth after writes')
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    label = a.label or f"seed{a.seed}"
    case = json.loads(a.stress) if a.stress else None
    rec = {"seed": a.seed, "ok": False, "error": None, **({"case": case} if case else {})}
    t_start = time.time()
    try:
        from mlm3 import skills as bench
        m = bench.connect(a.port)
        t0 = time.time()
        if case:                                            # a harder start (Justin's stress cases), same check
            from factory.evaluate import prepare_stress
            params, truth = prepare_stress(m, bench, case, a.task)
        else:
            params, truth = bench.prepare(m, a.task, a.seed)
        rec["prepare_seconds"] = round(time.time() - t0, 1)
        rec["params"] = _jsonable(params)

        spec = importlib.util.spec_from_file_location("skill_under_test", a.skill)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        tracer = Tracer()
        truth_trace, truth_time = [], [0.0]
        watch = json.loads(a.watch) if a.watch else None
        if watch:                                           # factory-side ground truth after each watched write
            def snap(label):
                t = time.time()
                try:
                    v = bench.metrics(m).get(watch["metric"])
                except Exception as ex:                     # noqa: BLE001
                    v = f"unreadable: {ex}"
                truth_time[0] += time.time() - t
                if len(truth_trace) < 300:
                    truth_trace.append({"after": label, "call": tracer.calls, "value": v})

            snap("start")
            tracer.after_set = lambda path: (snap(path.split(".", 1)[-1])
                                             if any(path.endswith(p) for p in watch["after_set"]) else None)
        log = io.StringIO()
        t1 = time.time()
        result = {}
        try:
            with contextlib.redirect_stdout(log):
                result = mod.run(Traced(m, tracer), **params) or {}
        except Exception:                                   # noqa: BLE001 - the skill's own failure is feedback
            rec["error"] = traceback.format_exc(limit=8)
        rec["seconds"] = round(time.time() - t1 - truth_time[0], 1)     # truth reads are not the skill's time
        if watch:
            rec["truth_metric"], rec["truth_trace"] = watch["metric"], truth_trace
        rec["result"] = _jsonable(result)
        rec["log"] = log.getvalue()[-4000:]
        rec.update(tracer.summary())

        t2 = time.time()
        ok, details = bench.check(m, a.task, params, truth, result if isinstance(result, dict) else {})
        rec["check_seconds"] = round(time.time() - t2, 1)
        rec["ok"], rec["details"] = bool(ok), _jsonable(details)
        if tracer.first_frame is not None:
            _thumb(tracer.first_frame, out / f"{label}_first.png")
            _thumb(tracer.last_frame, out / f"{label}_last.png")
    except Exception:                                       # noqa: BLE001 - bench / twin failure
        rec["error"] = rec.get("error") or ("BENCH ERROR (not the skill): " + traceback.format_exc(limit=8))
        rec["bench_error"] = True
    rec["twin_seconds"] = round(time.time() - t_start, 1)
    (out / f"{label}.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
