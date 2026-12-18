"""Logging wrapper around the AutoScript client, used only while the factory develops a skill.

It forwards every call to the real client and records frames, stage moves and settings changes (hardware-independent
counts for the log). It blocks what the skill must never do (any ``service`` access, i.e. ``twin.*`` configuration
calls; changes to never-touch settings; stage tilt where the task forbids it) by raising PermissionError, which the
LLM then sees as the skill's error. The delivered skill runs on the bare client; the wrapper changes nothing there.
"""
from __future__ import annotations

import inspect
import time

TREE = "autoscript_tem_microscope_client.tem_microscope"
READ_PREFIXES = ("get_", "is_")


class Recorder:
    def __init__(self, block_all=("service",), block_change=(), allow_tilt=False, on_frame=None, on_first_xy_move=None,
                 stage=None):
        self.block_all, self.block_change, self.allow_tilt = tuple(block_all), tuple(block_change), allow_tilt
        self.on_frame = on_frame            # callback(path, image) -> dict, its time is not counted as skill time
        self.events, self.frames, self.moves, self.sets = [], 0, 0, {}
        self.hook_seconds = 0.0
        self.on_first_xy_move, self.stage, self.xy_moved = on_first_xy_move, stage, False   # harness-only callback
        self.t0 = time.time()

    def _match(self, path, prefixes):
        return any(path == p or path.startswith(p + ".") for p in prefixes)

    def guard(self, path, kind):
        if self._match(path, self.block_all):
            raise PermissionError("not allowed in a skill: m.%s (twin-only or forbidden)" % path)
        if kind in ("set", "call") and self._match(path, self.block_change):
            if not (kind == "call" and path.rsplit(".", 1)[-1].startswith(READ_PREFIXES)):
                raise PermissionError("never-touch setting for this task: m.%s" % path)

    def log(self, kind, path, info=None):
        if len(self.events) < 400:
            self.events.append({"t": round(time.time() - self.t0, 2), "kind": kind, "path": path, "info": info})

    def wrap_call(self, fn, path):
        rec = self

        def call(*args, **kw):
            rec.guard(path, "call")
            name = path.rsplit(".", 1)[-1]
            if name in ("absolute_move", "relative_move", "absolute_move_safe", "relative_move_safe"):
                if not rec.allow_tilt:
                    for a in list(args) + list(kw.values()):
                        for ax in ("a", "b"):
                            v = getattr(a, ax, None)
                            if v not in (None, 0, 0.0) and (name.startswith("relative") or abs(v) > 1e-9):
                                raise PermissionError("stage tilt is never-touch for this task (StagePosition.%s)" % ax)
                rec.moves += 1
                rec.log("move", path, _short(args))
                if rec.on_first_xy_move and not rec.xy_moved and rec._is_xy(name, args, kw):
                    rec.xy_moved = True
                    t = time.time()
                    try:
                        rec.on_first_xy_move()
                    except Exception as ex:      # diagnostics must never break the skill
                        rec.log("hook_error", path, repr(ex))
                    rec.hook_seconds += time.time() - t
            out = fn(*args, **kw)
            if ".acquisition.acquire" in "." + path:
                rec.frames += 1
                t = time.time()
                info = {"args": _short(args)}
                if rec.on_frame:
                    try:
                        info.update(rec.on_frame(path, out) or {})
                    except Exception as ex:      # diagnostics must never break the skill
                        info["hook_error"] = repr(ex)
                rec.hook_seconds += time.time() - t
                rec.log("frame", path, info)
            elif not name.startswith(READ_PREFIXES):
                rec.log("call", path, _short(args))
            return out
        return call


def _xy_of(a):
    return getattr(a, "x", None), getattr(a, "y", None)


def _is_xy_move(self, name, args, kw):
    """True if this stage move changes x or y (a pure Z move is not)."""
    pos = list(args) + list(kw.values())
    cur = self.stage.position if self.stage is not None else None
    for a in pos:
        x, y = _xy_of(a)
        for v, axis in ((x, "x"), (y, "y")):
            if v is None:
                continue
            if name.startswith("relative"):
                if abs(v) > 0.5e-9:
                    return True
            elif cur is None or abs(v - getattr(cur, axis)) > 0.5e-9:
                return True
    return False


Recorder._is_xy = _is_xy_move


def _short(args):
    s = []
    for a in args:
        r = repr(a)
        s.append(r if len(r) < 80 else r[:77] + "...")
    return s


class Proxy:
    __slots__ = ("_t", "_p", "_r")

    def __init__(self, target, rec, path=""):
        object.__setattr__(self, "_t", target)
        object.__setattr__(self, "_p", path)
        object.__setattr__(self, "_r", rec)

    def __getattr__(self, n):
        path = self._p + "." + n if self._p else n
        self._r.guard(path, "get")
        v = getattr(self._t, n)
        if type(v).__module__.startswith(TREE):
            return Proxy(v, self._r, path)
        if inspect.ismethod(v) or inspect.isbuiltin(v):
            return self._r.wrap_call(v, path)
        return v

    def __setattr__(self, n, v):
        path = self._p + "." + n if self._p else n
        self._r.guard(path, "set")
        setattr(self._t, n, v)
        self._r.sets[path] = self._r.sets.get(path, 0) + 1
        self._r.log("set", path, _short([v]))

    def __dir__(self):
        return dir(self._t)

    def __repr__(self):
        return "<Proxy m.%s>" % self._p
