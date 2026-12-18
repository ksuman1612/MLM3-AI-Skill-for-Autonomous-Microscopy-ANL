"""Offline tests of the stateless mode's Claude Code CLI backend and the `python -m factory` entry point.
No twin, no API call and no real `claude` run: subprocess.run and shutil.which are replaced by fakes."""
import json
import subprocess
from pathlib import Path

import pytest

from factory import __main__ as entry
from factory.modes.stateless import llm as llm_mod
from factory.modes.stateless.llm import ClaudeCLI, LLMError, extract_code, image_block, resolve, text_block

PNG = bytes.fromhex("89504e470d0a1a0a0000000d4948445200000001000000010806000000"
                    "1f15c4890000000d49444154789c6360000002000154a24f5d0000000049454e44ae426082")
REPLY = "Diagnosis: the beam was off centre.\n\n```python\nSKILL = {}\ndef run(microscope, **params):\n    return {}\n```\n"


class FakeRun:
    def __init__(self, stdout, returncode=0):
        self.stdout, self.returncode, self.calls = stdout, returncode, []

    def __call__(self, cmd, **kw):
        cwd = Path(kw["cwd"])
        self.calls.append({"cmd": cmd, "input": kw["input"], "cwd": cwd,
                           "files": sorted(p.name for p in cwd.iterdir()), "encoding": kw.get("encoding")})
        return subprocess.CompletedProcess(cmd, self.returncode, self.stdout, "boom" if self.returncode else "")


def _reply(**over):
    r = {"type": "result", "subtype": "success", "is_error": False, "result": REPLY, "total_cost_usd": 0.4321,
         "usage": {"input_tokens": 10, "cache_creation_input_tokens": 2000, "cache_read_input_tokens": 300,
                   "output_tokens": 1500}, "modelUsage": {"claude-opus-5-5": {}}}
    return json.dumps({**r, **over})


@pytest.fixture
def cli(tmp_path, monkeypatch):
    monkeypatch.setattr(llm_mod.shutil, "which", lambda name: "/fake/bin/claude" if name == "claude" else None)
    fake = FakeRun(_reply())
    monkeypatch.setattr(llm_mod.subprocess, "run", fake)
    return ClaudeCLI("claude-opus-5-5", "high", 64000, tmp_path / "llm_calls.jsonl"), fake, tmp_path


def test_cli_text_only_has_no_tools(cli):
    llm, fake, _ = cli
    text = llm.complete("SYSTEM RULES", [text_block("write the skill")], "draft")
    cmd = fake.calls[0]["cmd"]
    assert cmd[:2] == ["/fake/bin/claude", "-p"]
    assert cmd[cmd.index("--model") + 1] == "claude-opus-5-5" and cmd[cmd.index("--effort") + 1] == "high"
    assert cmd[cmd.index("--tools") + 1] == "" and "--allowedTools" not in cmd
    assert cmd[cmd.index("--output-format") + 1] == "json" and "--no-session-persistence" in cmd
    assert "SYSTEM RULES" in cmd and fake.calls[0]["input"] == "write the skill"
    assert fake.calls[0]["files"] == [] and fake.calls[0]["encoding"] == "utf-8"
    code, diagnosis = extract_code(text)
    assert code.startswith("SKILL = {}") and diagnosis.startswith("Diagnosis")


def test_cli_images_become_files_read_only_in_their_folder(cli):
    llm, fake, tmp = cli
    png = tmp / "seed1_last.png"
    png.write_bytes(PNG)
    llm.complete("S", [text_block("fix it"), text_block("Camera frame seed1_last:"), image_block(png)], "repair")
    call = fake.calls[0]
    cmd = call["cmd"]
    assert cmd[cmd.index("--tools") + 1] == "Read" and cmd[cmd.index("--allowedTools") + 1] == "Read(./**)"
    assert call["cwd"] == tmp / "cli_inputs" / "call01_repair" and call["files"] == ["image1.png"]
    assert (call["cwd"] / "image1.png").read_bytes() == PNG
    assert "`image1.png`" in call["input"] and "Read tool" in call["input"] and "fix it" in call["input"]


def test_cli_accounting_comes_from_the_json(cli):
    llm, _, tmp = cli
    llm.complete("S", [text_block("a")], "draft")
    llm.complete("S", [text_block("b")], "repair")
    st = llm.stats()
    assert st["llm_calls"] == 2 and st["tokens"] == {"input": 20, "output": 3000, "cache_read": 600, "cache_write": 4000}
    assert st["list_price_usd"] == pytest.approx(0.8642)
    rows = [json.loads(x) for x in (tmp / "llm_calls.jsonl").read_text(encoding="utf-8").splitlines()]
    assert [r["tag"] for r in rows] == ["draft", "repair"] and rows[0]["model"] == "claude-opus-5-5"


def test_cli_errors_raise_llm_error(tmp_path, monkeypatch):
    monkeypatch.setattr(llm_mod.shutil, "which", lambda name: None)
    with pytest.raises(LLMError, match="not installed"):
        ClaudeCLI("m", "high", 1, tmp_path / "c.jsonl")
    monkeypatch.setattr(llm_mod.shutil, "which", lambda name: "/fake/claude")
    for fake, msg in ((FakeRun(_reply(is_error=True, result="usage limit")), "usage limit"),
                      (FakeRun("", returncode=1), "failed"), (FakeRun("not json"), "not JSON")):
        monkeypatch.setattr(llm_mod.subprocess, "run", fake)
        llm = ClaudeCLI("m", "high", 1, tmp_path / "c.jsonl")
        with pytest.raises(LLMError, match=msg):
            llm.complete("S", [text_block("x")], "draft")
        assert llm.calls == 0 and llm.failed_calls == 1


def test_resolve_picks_cli_without_a_key(monkeypatch):
    monkeypatch.setattr(llm_mod, "_key_from_windows_user_env", lambda: None)
    monkeypatch.delenv("ANTHROPIC_API_KEY", raising=False)
    monkeypatch.delenv("ANTHROPIC_BASE_URL", raising=False)
    assert resolve(None) == "cli" and resolve("auto") == "cli" and resolve("api") == "api"
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test-key-not-real")
    assert resolve("auto") == "api" and resolve("cli") == "cli"
    with pytest.raises(ValueError):
        resolve("gpt")


def test_entry_point_dry_run_plans_all_five(capsys):
    assert entry.main(["all", "--dry-run", "--llm", "cli", "--port", "7611"]) == 0
    out = capsys.readouterr().out
    for task in entry.TASKS:
        assert f"{task}:" in out
    assert "find_particles: train [1, 2, 3] holdout [21, 22, 23]" in out and "llm=cli" in out and "port 7611" in out


def test_entry_point_refuses_unknown_task():
    with pytest.raises(SystemExit):
        entry.main(["no_such_task", "--dry-run"])


def _passed(v, stress_ok=None, n_stress=4):
    run = {"seed": 1, "ok": True, "seconds": 10.0, "details": {}}
    agg = lambda n_ok, n: {"runs": [run] * n, "n_ok": n_ok, "seeds": list(range(n)), "tested": list(range(n)),
                           "complete": True, "mean_seconds": 10.0}
    a = {"version": v, "status": "tested", "passed_train": True, "train": agg(3, 3), "val": agg(3, 3), "mean_seconds": 10.0}
    if stress_ok is not None:
        a["stress"] = agg(stress_ok, n_stress)
        a["stress"]["runs"] = [{"seed": 6, "case": {"seed": 6, "backlash": "0.05,0.25"}, "ok": False, "seconds": 3.0,
                                "details": {"end_um": 40.0}}]
    return a


def test_stress_cases_come_from_the_shared_task_files():
    from factory.modes.stateless import config, seeds
    assert config.load_task("eucentric_height")["stress"]["backlash"] == ["0.05,0.25", "0"]
    assert config.load_task("tem_autofocus")["stress"]["specimens"][0] == "hole"
    assert config.load_task("center_c2_aperture")["stress"] is None
    assert "stress" not in config.task_brief(config.load_task("tem_autofocus"))        # the LLM never sees the list
    assert "stress_exam" not in config.load_task("tem_autofocus")
    cfg = config.load_task("eucentric_height")
    seeds.check_held_out(cfg)
    with pytest.raises(seeds.SeedLeak):
        seeds.check_held_out({**cfg, "stress": {**cfg["stress"], "seeds": [600, 602]}})


def test_a_failed_stress_case_blocks_the_score_and_is_shown():
    from factory.modes.stateless import config, evaluator, loop
    assert loop.version_score(_passed(1)) is not None                    # no stress stage: as before
    assert loop.version_score(_passed(2, stress_ok=4)) is not None
    assert loop.version_score(_passed(3, stress_ok=3)) is None
    assert loop.rank(_passed(4, stress_ok=4)) > loop.rank(_passed(5, stress_ok=3))
    failed = _passed(6, stress_ok=3)
    text = loop._content_text(loop.repair_content(config.load_task("eucentric_height"), 7, [failed], failed, failed,
                                                  "x = 1", "x = 1", Path(".")))
    assert "stress cases (harder starts): 3/4" in text and '"backlash": "0.05,0.25"' in text
    assert evaluator.label({"seed": 6, "backlash": "0.05,0.25"}) == "stress_6_backlash0.05-0.25"
    assert evaluator.label(3) == "seed3"
