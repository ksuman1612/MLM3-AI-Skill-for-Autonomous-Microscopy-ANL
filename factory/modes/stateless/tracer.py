"""Transparent proxy around the AutoScript client: counts the skill's microscope calls (twin calls), times them and
keeps the first and last camera frames for feedback (Suman Kumari). The skill sees the same API; values passed back in are unwrapped.

Counted as one twin call: each method call, each property write, and each property read that returns a value
(reads that only return a sub-service such as `m.optics` are local and not counted).
"""
from __future__ import annotations

import time
from collections import Counter

import numpy as np


def _is_service(v) -> bool:
    mod = type(v).__module__ or ""
    return (mod.startswith("autoscript") and "structures" not in mod and "enumerations" not in mod
            and not isinstance(v, (list, tuple, dict, str, bytes, int, float, bool)))


class Tracer:
    def __init__(self, keep_trace=40):
        self.calls = 0
        self.by_path = Counter()
        self.seconds_by_path = Counter()
        self.trace = []                    # last calls (path, short args, seconds)
        self.keep_trace = keep_trace
        self.frames = 0
        self.first_frame = None
        self.last_frame = None
        self.after_set = None              # optional callback(path) after each property write or call (truth watch)

    def record(self, kind, path, args="", dt=0.0):
        self.calls += 1
        self.by_path[f"{kind} {path}"] += 1
        self.seconds_by_path[f"{kind} {path}"] += dt
        self.trace.append(f"{kind:4s} {path}{args}  [{dt:.2f}s]")
        if len(self.trace) > self.keep_trace:
            self.trace.pop(0)

    def frame(self, img):
        data = getattr(img, "data", None)
        if isinstance(data, np.ndarray):
            self.frames += 1
            if self.first_frame is None:
                self.first_frame = data.copy()
            self.last_frame = data.copy()

    def summary(self, top=15) -> dict:
        return {"twin_calls": self.calls, "frames": self.frames,
                "top_calls": [{"call": k, "n": n, "seconds": round(self.seconds_by_path[k], 2)}
                              for k, n in self.by_path.most_common(top)],
                "last_calls": list(self.trace)}


def _short(a, k):
    parts = [repr(x)[:40] for x in a] + [f"{n}={v!r}"[:40] for n, v in k.items()]
    return "(" + ", ".join(parts) + ")"


def unwrap(v):
    if isinstance(v, Traced):
        return object.__getattribute__(v, "_obj")
    if isinstance(v, (list, tuple)):
        return type(v)(unwrap(x) for x in v)
    return v


class Traced:
    __slots__ = ("_obj", "_tr", "_path")

    def __init__(self, obj, tracer: Tracer, path="m"):
        object.__setattr__(self, "_obj", obj)
        object.__setattr__(self, "_tr", tracer)
        object.__setattr__(self, "_path", path)

    def __getattr__(self, name):
        obj, tr, base = (object.__getattribute__(self, s) for s in ("_obj", "_tr", "_path"))
        path = f"{base}.{name}"
        t0 = time.time()
        val = getattr(obj, name)
        dt = time.time() - t0
        if callable(val) and not isinstance(val, type) and not _is_service(val):
            def call(*a, **k):
                t1 = time.time()
                r = val(*unwrap(list(a)), **{n: unwrap(v) for n, v in k.items()})
                tr.record("call", path, _short(a, k), time.time() - t1)
                if "acquire" in name:
                    tr.frame(r)
                if tr.after_set is not None:            # truth watch after method calls too (e.g. stage moves)
                    tr.after_set(path)
                return Traced(r, tr, path + "()") if _is_service(r) else r
            return call
        if _is_service(val):
            return Traced(val, tr, path)
        tr.record("get", path, "", dt)
        return val

    def __setattr__(self, name, value):
        obj, tr, base = (object.__getattribute__(self, s) for s in ("_obj", "_tr", "_path"))
        t0 = time.time()
        setattr(obj, name, unwrap(value))
        tr.record("set", f"{base}.{name}", f" = {value!r}"[:50], time.time() - t0)
        if tr.after_set is not None:
            tr.after_set(f"{base}.{name}")

    def __repr__(self):
        return repr(object.__getattribute__(self, "_obj"))

    def __str__(self):
        return str(object.__getattribute__(self, "_obj"))

    def __iter__(self):
        return iter(object.__getattribute__(self, "_obj"))

    def __len__(self):
        return len(object.__getattribute__(self, "_obj"))

    def __eq__(self, other):
        return object.__getattribute__(self, "_obj") == unwrap(other)

    def __hash__(self):
        return hash(object.__getattribute__(self, "_obj"))
