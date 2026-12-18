"""Prove `python -m factory` runs Suman Kumari's loop as the frame, without an LLM call, on fresh twins.

    python -m tests.stateless_frame_check --port 7611 --skill <her delivered C2 skill> --out results/stateless_frame_check

Each part prints `CHECK <name>: PASS/FAIL`:
  dry_run         `python -m factory all --dry-run --llm cli`: one plan line per task, every seed guard passes
  c2_end_to_end   `python -m factory center_c2_aperture --llm cli` with a stub client: train -> holdout -> score phase
                  -> delivered file; v002 is a broken file the gate refuses
  cli_images      the repair prompt of that real run, given to the CLI backend with subprocess.run faked: its camera
                  thumbnail becomes a PNG in the call's folder, the prompt names it, Read is the only tool
  find_particles  the new task file loads, its seeds pass the guard, and one stub version runs on train seed 1
  stress_stage    the stress stage on the hand-in eucentric_height skill, cut to two cases of seed 6: a larger height
                  error on the run's twin, and a tilt backlash on a second fresh twin (port + 2)
The stub replaces both backends in the loop, so no `claude` process and no API request is made.
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import socket
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from factory import __main__ as entry
from factory import twin
from factory.modes.stateless import config, knowledge, loop
from factory.modes.stateless import llm as llm_mod

from tests.stateless_mode_check import BROKEN
from tests.stateless_stub_llm import install

EMPTY_FP = '''SKILL = {"name": "find_particles", "task": "find_particles", "instrument": "TEM",
         "description": "a stub version that finds nothing", "parameters": {"size_nm": "[min, max]", "aspect": "[min, max]"}}


def run(microscope, size_nm=(10.0, 30.0), aspect=(1.0, 1.6)):
    return {"positions_nm": []}
'''


def port_free(port: int) -> bool:
    with socket.socket() as s:
        return s.connect_ex(("127.0.0.1", port)) != 0


def latest_run(task: str) -> dict:
    run_dir = max((config.RUNS_DIR / task).glob("2*"), key=lambda p: p.name)
    return {"dir": run_dir, "state": json.loads((run_dir / "run.json").read_text(encoding="utf-8"))}


def versions(state: dict) -> list:
    return [{"version": a["version"], "status": a["status"], "problems": a.get("problems"),
             "train": (a.get("train") or {}).get("n_ok"), "train_tested": (a.get("train") or {}).get("tested"),
             "holdout": (a.get("val") or {}).get("n_ok"), "score": a.get("score"),
             "details": [r.get("details") for r in (a.get("train") or {}).get("runs", [])]}
            for a in state["attempts"]]


def check_dry_run(port: int, ev: dict) -> bool:
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        code = entry.main(["all", "--dry-run", "--llm", "cli", "--port", str(port)])
    lines = [x for x in buf.getvalue().splitlines() if x.strip()]
    ev["dry_run"] = {"exit": code, "lines": lines}
    return code == 0 and all(any(x.startswith(f"{t}:") and "seed guard ok" in x for x in lines) for t in entry.TASKS)


def check_c2(skill_source: str, port: int, ev: dict) -> bool:
    made = install(loop, [f"A good first draft.\n\n```python\n{skill_source}```\n",
                          f"A faster attempt.\n\n```python\n{BROKEN}```\n",
                          "```general\n- stub run, no lesson\n```\n"])
    before = port_free(port)
    with tempfile.TemporaryDirectory() as tmp:                 # the stub's distill must not rewrite the mode's lessons
        knowledge.KNOW_DIR = Path(tmp) / "knowledge"
        code = entry.main(["center_c2_aperture", "--llm", "cli", "--port", str(port),
                           "--max-iterations", "3", "--max-llm-calls", "4"])
    after = port_free(port)
    run = latest_run("center_c2_aperture")
    st = run["state"]
    delivered = config.SKILLS_DIR / "center_c2_aperture.py"
    ev["c2_end_to_end"] = {"exit": code, "status": st["status"], "llm_route": st["llm"], "llm_calls": st["llm_calls"],
                           "stub_tags": made[0].tags if made else [], "versions": versions(st),
                           "delivered_score": st.get("delivered_score"), "delivered_file_exists": delivered.is_file(),
                           "twin_port_free_before": before, "twin_port_free_after": after,
                           "files_written": sorted(p.name for p in run["dir"].iterdir())}
    first, second = st["attempts"][0], st["attempts"][1]
    return (code == 0 and before and after and "stub" in st["llm"] and first["passed_train"]
            and (first.get("val") or {}).get("n_ok") == 3 and first["score"] is not None
            and second["status"] == "static_fail" and st["status"].startswith("success") and delivered.is_file()
            and made and made[0].tags[:2] == ["draft", "repair"])


def check_cli_images(ev: dict) -> bool:
    run = latest_run("center_c2_aperture")
    st, run_dir = run["state"], run["dir"]
    cfg = config.load_task("center_c2_aperture")
    first, second = st["attempts"][0], st["attempts"][1]
    content = loop.repair_content(cfg, 3, st["attempts"], first, first, "x = 1", "x = 1", run_dir)
    seen = []

    def fake_run(cmd, **kw):
        seen.append({"cmd": cmd, "cwd": Path(kw["cwd"]), "input": kw["input"],
                     "files": sorted(p.name for p in Path(kw["cwd"]).iterdir())})
        reply = {"is_error": False, "result": "ok\n```python\nx = 1\n```\n", "usage": {"input_tokens": 1}}
        return subprocess.CompletedProcess(cmd, 0, json.dumps(reply), "")

    real_run, real_which = llm_mod.subprocess.run, llm_mod.shutil.which
    llm_mod.subprocess.run, llm_mod.shutil.which = fake_run, lambda name: "claude"
    try:
        with tempfile.TemporaryDirectory() as tmp:
            cli = llm_mod.ClaudeCLI("claude-opus-5-5", "high", 64000, Path(tmp) / "llm_calls.jsonl")
            reply = cli.complete("system", content, "repair")
            call = seen[0]
            png = call["cwd"] / "image1.png"
            ok_png = png.is_file() and png.read_bytes()[:4] == b"\x89PNG"
    finally:
        llm_mod.subprocess.run, llm_mod.shutil.which = real_run, real_which
    cmd = call["cmd"]
    n_images = sum(b["type"] == "image" for b in content)
    ev["cli_images"] = {"images_in_prompt": n_images, "files_in_call_folder": call["files"], "png_header_ok": ok_png,
                        "tools": cmd[cmd.index("--tools") + 1], "allowed": cmd[cmd.index("--allowedTools") + 1],
                        "prompt_mentions_file": "`image1.png`" in call["input"], "code_extracted": loop.extract_code(reply)[0]}
    return (n_images == 1 and call["files"] == ["image1.png"] and ok_png and ev["cli_images"]["tools"] == "Read"
            and ev["cli_images"]["prompt_mentions_file"] and ev["cli_images"]["code_extracted"] == "x = 1\n"
            and second["status"] == "static_fail")


def check_find_particles(port: int, ev: dict) -> bool:
    made = install(loop, [f"Finds nothing, to test the frame.\n\n```python\n{EMPTY_FP}```\n"])
    before = port_free(port)
    code = entry.main(["find_particles", "--llm", "cli", "--port", str(port), "--max-iterations", "1", "--no-lessons"])
    after = port_free(port)
    st = latest_run("find_particles")["state"]
    ev["find_particles"] = {"exit": code, "status": st["status"], "seeds": st["seeds"], "versions": versions(st),
                            "stub_tags": made[0].tags if made else [], "twin_port_free_before": before,
                            "twin_port_free_after": after}
    a = st["attempts"][0]
    d = (a.get("train") or {}).get("runs", [{}])[0].get("details") or {}
    return (code == 1 and before and after and a["status"] == "tested" and a["train"]["tested"] == [1]
            and "f1" in d and d.get("true", 0) > 0 and st["status"] == "stopped: max iterations")


def check_stress_stage(port: int, out: Path, ev: dict) -> bool:
    cfg = config.load_task("eucentric_height", {"port": port})
    cfg["stress"] = {"backlash": ["0.05,0.25"], "z_offset_um": [150], "seeds": [6, 6]}
    skill = config.REPO_ROOT / "skills" / "eucentric_height.py"
    before = port_free(port) and port_free(port + 2)
    with tempfile.TemporaryDirectory() as tmp:
        with twin.fresh(port, Path(tmp) / "twin.log"):
            st = loop.stress_stage(skill, cfg, Path(tmp) / "v001" / "stress", print)
        logs = sorted(p.name for p in Path(tmp).rglob("*.log"))
    after = port_free(port) and port_free(port + 2)
    ev["stress_stage"] = {"cases": st["seeds"], "tested": st["tested"], "n_ok": st["n_ok"], "bench_error": st["bench_error"],
                          "per_case": [{k: r.get(k) for k in ("case", "ok", "seconds", "details", "error")} for r in st["runs"]],
                          "twin_logs": logs, "ports_free_before": before, "ports_free_after": after}
    return (before and after and not st["bench_error"] and len(st["runs"]) == 2
            and all(r.get("case") and r.get("details") for r in st["runs"]) and any(n.startswith("twin_stress") for n in logs))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--port", type=int, required=True)
    ap.add_argument("--skill", required=True, help="Suman's delivered center_c2_aperture skill")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    source = Path(a.skill).read_text(encoding="utf-8")
    ev = {"checked": time.strftime("%Y-%m-%d %H:%M:%S"), "port": a.port,
          "note": "no LLM call: a stub client replaced both the API and the CLI backend"}
    results = {}
    for name, fn in (("dry_run", lambda: check_dry_run(a.port, ev)),
                     ("c2_end_to_end", lambda: check_c2(source, a.port, ev)),
                     ("cli_images", lambda: check_cli_images(ev)),
                     ("find_particles", lambda: check_find_particles(a.port, ev)),
                     ("stress_stage", lambda: check_stress_stage(a.port, out, ev))):
        results[name] = bool(fn())
        print(f"CHECK {name}: {'PASS' if results[name] else 'FAIL'}", flush=True)
    ev["results"] = results
    text = json.dumps(ev, indent=1, default=str).replace(str(config.REPO_ROOT), "<repo>")
    (out / "evidence.json").write_text(text, encoding="utf-8")
    return 0 if all(results.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
