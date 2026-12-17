"""The LLM behind the factory. One function, so another model (ALCF, API) can replace it."""
import json
import os
import shutil
import subprocess
import tempfile
import time


def claude(system: str, prompt: str, model: str = "opus", effort: str | None = None) -> dict:
    """One isolated call of the Claude Code CLI: no tools, no settings, no project files, run in an empty folder."""
    t, exe = time.time(), shutil.which("claude")                      # which() also finds claude.cmd on Windows
    if not exe:
        raise RuntimeError("Claude Code is not installed or not on the PATH: https://claude.com/claude-code")
    with tempfile.TemporaryDirectory() as empty, tempfile.TemporaryDirectory() as other:
        say = ["--system-prompt", system]
        if os.name == "nt":                                          # a Windows command line cannot carry a text of many lines
            file = os.path.join(other, "system.md")
            with open(file, "w", encoding="utf-8") as f:
                f.write(system)
            say = ["--system-prompt-file", file]
        p = subprocess.run([exe, "-p", "--model", model, *(["--effort", effort] if effort else []), *say, "--tools", "", "--setting-sources", "",
                            "--strict-mcp-config", "--disable-slash-commands", "--no-session-persistence",
                            "--output-format", "json"], input=prompt, capture_output=True, text=True, encoding="utf-8", cwd=empty, timeout=1200)
    if p.returncode:
        raise RuntimeError("claude failed: " + (p.stderr or p.stdout)[-600:])
    r = json.loads(p.stdout)
    if r.get("is_error"):
        raise RuntimeError("claude error: " + str(r.get("result"))[:600])
    u = r.get("usage", {})
    return {"text": r["result"], "seconds": round(time.time() - t, 1), "models": list(r.get("modelUsage", {})),
            "input_tokens": sum(u.get(k, 0) for k in ("input_tokens", "cache_creation_input_tokens", "cache_read_input_tokens")),
            "output_tokens": u.get("output_tokens", 0), "list_price_usd": r.get("total_cost_usd")}
