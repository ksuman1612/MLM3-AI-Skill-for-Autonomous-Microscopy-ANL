"""Suman Kumari's offline tests for the `stateless` mode (no twin, no API call): python -m pytest tests/test_stateless.py -q"""
from pathlib import Path

import numpy as np
import pytest

from factory.modes.stateless import config, loop, seeds, static_check
from factory.modes.stateless.llm import extract_code
from factory.modes.stateless.tracer import Traced, Tracer

GOOD = '''import numpy as np
from autoscript_tem_microscope_client.structures import Point
SKILL = {"name": "center_c2_aperture", "task": "center_c2_aperture", "instrument": "TEM",
         "description": "d", "parameters": {}}
def run(microscope, **params):
    return {}
'''


def test_static_good():
    assert static_check.check(GOOD, "center_c2_aperture", ["run_aperture_centering"]) == []


def test_static_bad():
    bad = GOOD.replace("import numpy as np", "import os") + (
        "\ndef f(m):\n    m.service.autoscript.server.configuration.get_value('twin.metrics')\n"
        "    m.auto_functions.run_aperture_centering()\n")
    p = " ".join(static_check.check(bad, "center_c2_aperture", ["run_aperture_centering"]))
    for s in ("'os'", "configuration", "get_value", "twin-only", "run_aperture_centering"):
        assert s in p
    assert static_check.check("def run(:", "x")[0].startswith("SyntaxError")
    # run 20261216-135136 v001 was rejected for prose in its docstring: a sentence ending in "twin." is allowed
    prose = '"""Centre the C2 condenser aperture on the beam axis of the TEM twin.\n\nDetails."""\n' + GOOD
    assert static_check.check(prose, "center_c2_aperture", ["run_aperture_centering"]) == []


def test_gate_adds_the_strict_checker():
    """The mode runs a file only when the team's factory/checker.py accepts it too."""
    assert static_check.gate(GOOD, "center_c2_aperture", ["run_aperture_centering"]) == []
    sneaky = GOOD.replace("    return {}", "    return getattr(microscope, 'optics')")
    assert static_check.check(sneaky, "center_c2_aperture") == []        # the lighter gate lets it pass
    assert any("getattr" in p for p in static_check.gate(sneaky, "center_c2_aperture"))


def test_extract_code():
    code, diag = extract_code("diagnosis here\n```python\nx = 1\n```\n")
    assert code == "x = 1\n" and diag == "diagnosis here"
    assert extract_code("no code")[0] is None


def test_prompts_build():
    cfg = config.load_task("center_c2_aperture")
    s = loop.build_system(cfg)
    assert "center_c2_aperture" in s and "aperture_mechanisms.C2" in s
    assert "{api_reference}" not in s and "{task_brief}" not in s
    assert "train_seeds" not in s                     # seeds stay out of the cached prompt
    assert "tem_autofocus" in loop.draft_content(cfg)[0]["text"]


# fake AutoScript objects (module name starting with "autoscript" makes them services for the tracer)
class _Img:
    def __init__(self):
        self.data = np.ones((8, 8))


class _Mech:
    def __init__(self):
        self.position = (0.0, 0.0)


class _Optics:
    def __init__(self):
        self.intensity = 0.5
        self.C2 = _Mech()

    def acquire(self, n):
        return _Img()


class _M:
    def __init__(self):
        self.optics = _Optics()


for _c in (_Mech, _Optics, _M):
    _c.__module__ = "autoscript_fake.services"


def test_tracer_counts():
    tr, raw = Tracer(), _M()
    m = Traced(raw, tr)
    m.optics.intensity = 0.7                           # set
    assert m.optics.intensity == 0.7                   # get
    c2 = m.optics.C2                                   # service: not counted
    c2.position = (1e-6, 0.0)                          # set
    img = m.optics.acquire(256)                        # call + frame
    assert raw.optics.intensity == 0.7 and raw.optics.C2.position == (1e-6, 0.0)
    assert img.data.shape == (8, 8)
    s = tr.summary()
    assert s["twin_calls"] == 4 and s["frames"] == 1


def test_seed_spec_disjoint():
    cfg = config.load_task("center_c2_aperture")
    seeds.check_spec(cfg)                                   # the shipped spec is clean
    with pytest.raises(seeds.SeedLeak):
        seeds.check_spec({**cfg, "test_seeds": [3, 100]})   # 3 is a train seed
    with pytest.raises(seeds.SeedLeak):
        seeds.check_spec({**cfg, "val_seeds": [1, 51]})


def test_seed_ledger_never_crosses(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "RUNS_DIR", tmp_path)
    t = "center_c2_aperture"
    seeds.check_use(t, "train", [1, 2, 3])
    seeds.record(t, "train", [1, 2], "run1", "v001")
    seeds.record(t, "val", [51], "run1", "v002")
    with pytest.raises(seeds.SeedLeak):
        seeds.check_use(t, "test", [2, 100])                # 2 was used in development
    with pytest.raises(seeds.SeedLeak):
        seeds.check_use(t, "val", [1])                      # a train seed keeps its role
    seeds.check_use(t, "test", [100, 101])
    seeds.record(t, "test", [100, 101], "eval-1", skill="skills/x.py")
    with pytest.raises(seeds.SeedLeak):
        seeds.check_use(t, "train", [101])                  # a test seed never goes back to development
    assert seeds.used(t) == {"train": {1, 2}, "val": {51}, "probe": set(), "test": {100, 101}}
    assert "overlap: **none**" in (tmp_path / t / "SEEDS.md").read_text(encoding="utf-8")


# ---------------------------------------------------------------- truth trajectory, probe prompt, probe seed
def test_tracer_after_set_and_truth_feedback():
    tr, raw = Tracer(), _M()
    seen = []
    tr.after_set = seen.append
    m = Traced(raw, tr)
    m.optics.C2.position = (1.0, 2.0)
    assert seen == ["m.optics.C2.position"]
    trace = [{"after": "start", "call": 0, "value": 0.34}] + [
        {"after": "aperture_mechanisms.C2.position", "call": i, "value": 0.34 - 0.01 * i} for i in range(1, 40)]
    text = loop.truth_feedback("c2Aperture", trace)
    assert "start (call 0): 0.34" in text and "more ..." in text and "best reached" in text


def test_system_prompt_has_no_probe_or_placeholders():
    cfg = config.load_task("center_c2_aperture")
    s = loop.build_system(cfg)
    assert "Probe measurements" not in s and "{probe}" not in s and "{lessons}" not in s
    assert "probe_seed" not in cfg


def test_probe_seed_is_development(tmp_path, monkeypatch):     # old ledger entries with role "probe" still count
    monkeypatch.setattr(config, "RUNS_DIR", tmp_path)
    cfg = config.load_task("center_c2_aperture")
    with pytest.raises(seeds.SeedLeak):
        seeds.check_spec({**cfg, "probe_seed": 100})        # 100 is a test seed
    seeds.record("center_c2_aperture", "probe", [0], "run1", "probe")
    with pytest.raises(seeds.SeedLeak):
        seeds.check_use("center_c2_aperture", "test", [0])
    with pytest.raises(seeds.SeedLeak):
        seeds.check_use("center_c2_aperture", "train", [0])


# ---------------------------------------------------------------- cross-run lessons
def test_lessons_roundtrip(tmp_path, monkeypatch):
    from factory.modes.stateless import knowledge
    monkeypatch.setattr(knowledge, "KNOW_DIR", tmp_path / "knowledge")
    t = "center_c2_aperture"
    # a fresh factory starts with the built-in general lessons, no task lessons
    assert knowledge.general_source().startswith("built-in")
    assert "A-B-A" in knowledge.prompt_text(t) and "## This task\n\n(none yet)" in knowledge.prompt_text(t)
    monkeypatch.setattr(knowledge, "BASE_GENERAL", tmp_path / "missing.md")
    assert "first run" in knowledge.prompt_text(t) and knowledge.digest(t) == "none"
    blocks = knowledge.parse("x\n```general\n- frames take 3 s\n```\n```task\n- jacobian sign is inverted\n```")
    assert blocks == {"general": "- frames take 3 s", "task": "- jacobian sign is inverted"}
    knowledge.save(t, blocks, "run1")
    d1 = knowledge.digest(t)
    assert "frames take 3 s" in knowledge.prompt_text(t) and d1 != "none"
    knowledge.save(t, {"task": "- new"}, "run2")                       # old version kept in history
    assert any("before" in p.name for p in (tmp_path / "knowledge" / "history").iterdir())
    assert knowledge.digest(t) != d1
    cfg = config.load_task(t)
    assert "{lessons}" not in loop.build_system(cfg) and "lessons disabled" in loop.build_system({**cfg, "no_lessons": True})


def _tested(v, end, secs, ok=False):
    run = {"seed": 1, "ok": ok, "seconds": secs, "details": {"start": 0.34, "end": end}}
    return {"version": v, "status": "tested", "passed_train": False,
            "train": {"runs": [run], "n_ok": int(ok), "seeds": [1, 2, 3], "tested": [1], "complete": False,
                      "mean_seconds": secs}}


def test_rank_prefers_progress_over_speed():
    # run 20261216-130644, seed 1: v002 was fastest but furthest from the target, and was ranked best
    a = [_tested(1, 0.0212, 39.1), _tested(2, 0.0419, 35.4), _tested(3, 0.0194, 42.8), _tested(4, 0.0192, 40.8)]
    best = max(a, key=lambda x: loop.rank(x, "end"))
    assert best["version"] == 4
    crashed = _tested(5, None, 5.0)
    assert loop.progress(crashed, "end") == float("inf")
    assert loop.rank(crashed, "end") < loop.rank(a[1], "end")
    assert max(a, key=lambda x: loop.rank(x))["version"] == 2       # without a progress key: speed (old behaviour)
    a[1]["progress"] = loop.progress(a[1], "end")
    assert "mean final error 0.0419" in loop.attempt_line(a[1])


def test_rank_prefers_speed_once_everything_passes():
    def passing(v, end, secs):
        a = _tested(v, end, secs, ok=True)
        a.update(passed_train=True, mean_seconds=secs,
                 val={"n_ok": 3, "seeds": [51, 52, 53], "success_rate": 1.0, "mean_seconds": secs})
        return a
    slow_close, fast_less_close = passing(1, 0.0004, 20.7), passing(2, 0.0012, 9.5)
    assert max([slow_close, fast_less_close], key=lambda x: loop.rank(x, "end"))["version"] == 2
    holdout_fail = passing(3, 0.0001, 5.0)
    holdout_fail["val"]["n_ok"] = 2
    assert loop.rank(holdout_fail, "end") < loop.rank(slow_close, "end")


def test_version_score_and_optimise_prompt():
    a = _tested(1, 0.001, 4.6, ok=True)
    a.update(passed_train=True, mean_seconds=4.9, val={"n_ok": 3, "seeds": [51, 52, 53]})
    assert loop.version_score(a) == round(1 / (1 + 4.9 / 300), 4)
    a["val"]["n_ok"] = 2
    assert loop.version_score(a) is None                     # a failed holdout seed scores nothing
    assert loop.version_score(_tested(2, 0.001, 3.0, ok=True)) is None
    text = loop.OPTIMIZE_TEXT.format(status="v002 passed.", best=2, best_score=0.9839, best_s=4.9, gain=0.005)
    assert "v002" in text and "0.9839" in text and "0.005" in text
    cfg = config.load_task("center_c2_aperture")
    assert "time_budget_s" not in cfg and cfg["optimize_score"] and "maximise the challenge score" in config.task_brief(cfg)


def test_credentials_come_from_the_environment(tmp_path, monkeypatch):
    from factory.modes.stateless import llm as llm_mod
    from factory.modes.stateless.llm import ClaudeLLM
    monkeypatch.setattr(llm_mod, "_key_from_windows_user_env", lambda: None)   # ignore a real key saved with setx
    log = tmp_path / "calls.jsonl"
    argo = "https://apps.example.gov/argoapi"
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-key-not-real")
    monkeypatch.setenv("ANTHROPIC_BASE_URL", argo)
    llm = ClaudeLLM("claude-opus-5-5", "high", 100, log)
    assert "own key" in llm.route and "argoapi" not in str(llm.client.base_url)   # a key never goes to Argo
    assert llm.client.api_key == "test-key-not-real"
    monkeypatch.delenv("ANTHROPIC_API_KEY")
    llm = ClaudeLLM("claude-opus-5-5", "high", 100, log)
    assert llm.route.startswith("Argo gateway") and llm.client.api_key           # login name, any OS


def test_plateau_rule_on_todays_runs():
    def runs(*ends):
        out = []
        for i, e in enumerate(ends, 1):
            a = _tested(i, e, 30.0)
            a["progress"] = loop.progress(a, "end")
            out.append(a)
        return out
    fresh = runs(0.076, 0.071, 0.068)                         # fresh test: fires before v004
    s = loop.plateau(fresh)
    assert s and s["before"] == 0.076 and s["since"] == 0.068
    assert loop.plateau(runs(0.026, 0.023, 0.0231))           # cold start: fires before v005
    assert loop.plateau(runs(0.0212, 0.0419, 0.0194))         # run 1: fires before v004
    assert loop.plateau(runs(0.076, 0.071)) is None           # too few versions
    assert loop.plateau(runs(0.3, 0.1, 0.02)) is None         # real progress
    content = loop.repair_content(config.load_task("center_c2_aperture"), 4, fresh, fresh[2], fresh[2],
                                  "x = 1", "x = 1", Path("."), s)
    text = loop._content_text(content)
    assert "Progress has stalled" in text and "A-B-A" in text and "0.076" in text


def test_score_columns(tmp_path, monkeypatch):
    import json
    from factory.modes.stateless import report
    monkeypatch.setattr(config, "RUNS_DIR", tmp_path)
    full = {"seeds": [51, 52, 53], "n_ok": 3, "mean_seconds": 40.0, "complete": True}
    assert abs(report.score(full) - 1 / (1 + 40 / 300)) < 1e-9                  # 0.882
    a = _tested(1, 0.0212, 39.1)
    a["train"].update(twin_calls=25, twin_seconds=39.0, score=0.0)
    row = report._attempt_row(a, "end")
    assert "0.000*" in row and "0.0212" in row                                   # fail-fast lower bound, final error
    ev = tmp_path / "center_c2_aperture" / "eval-1"
    ev.mkdir(parents=True)
    (ev / "eval.json").write_text(json.dumps({**full, "seeds": [100, 101, 102, 103, 104], "n_ok": 4,
                                              "score": 0.8 / (1 + 40 / 300), "skill": "skills/c2.py",
                                              "skill_sha": "abc", "twin_calls": 99}), encoding="utf-8")
    for rid, calls, distill, mins, deliv in (("r1", 5, 1, 3.0, None), ("r2", 2, 1, 6.0, "skills/c2.py")):
        d = tmp_path / "center_c2_aperture" / rid
        d.mkdir()
        (d / "run.json").write_text(json.dumps({"task": "center_c2_aperture", "run_id": rid, "llm": "claude",
                                                "status": "success", "iterations": calls - distill,
                                                "llm_calls": calls, "distill_calls": distill,
                                                "twin_seconds": mins * 60, "attempts": [], "delivered": deliv}),
                                    encoding="utf-8")
    report.write_overview()
    text = (tmp_path / "SUMMARY.md").read_text(encoding="utf-8")
    assert "Test-seed evaluations" in text and "| 4/5 | 40.0 | 0.706 |" in text
    # per-task totals: r1 (failed) + r2 (delivered) is the cost of getting to the skill
    assert "| center_c2_aperture: **to the delivered skill** | 2 | 5 | 5+2 | 0/0 | 9.0 | run r2 | 4/5 | 0.706 |" in text


def test_llm_retries_dropped_stream(tmp_path, monkeypatch):
    import types
    from factory.modes.stateless import llm as llm_mod
    monkeypatch.setattr(llm_mod.time, "sleep", lambda s: None)
    c = llm_mod.ClaudeLLM.__new__(llm_mod.ClaudeLLM)
    llm_mod._Base.__init__(c, tmp_path / "calls.jsonl")

    class APIStatusError(Exception):
        def __init__(self, message, status_code):
            super().__init__(message)
            self.message, self.status_code = message, status_code

    errs = types.SimpleNamespace(APIStatusError=APIStatusError, APIConnectionError=type("CE", (Exception,), {}),
                                 AuthenticationError=type("AE", (Exception,), {}),
                                 RateLimitError=type("RE", (Exception,), {}))
    c.anthropic, c.model, c.effort, c.max_tokens = errs, "m", "high", 100
    dropped = APIStatusError("peer closed connection (incomplete chunked read)", 200)

    class Msg:
        usage = type("U", (), {"input_tokens": 1, "output_tokens": 2, "cache_read_input_tokens": 0,
                               "cache_creation_input_tokens": 0})()
        stop_reason, model = "end_turn", "m"
        content = [type("B", (), {"type": "text", "text": "```python\nx=1\n```"})()]

    tries = []

    class Stream:
        def __enter__(self):
            tries.append(1)
            if len(tries) < 3:
                raise dropped
            return self

        def __exit__(self, *a):
            return False

        def get_final_message(self):
            return Msg()

    c.client = type("C", (), {"beta": type("B", (), {"messages": type("M", (), {
        "stream": staticmethod(lambda **kw: Stream())})()})()})()
    assert "x=1" in c.complete("sys", [], "repair")
    assert len(tries) == 3 and c.calls == 1 and c.failed_calls == 2
    tries.clear()
    with pytest.raises(llm_mod.LLMError, match="after 3 attempt"):
        Stream.__enter__ = lambda self: (tries.append(1), (_ for _ in ()).throw(dropped))
        c.complete("sys", [], "repair")
