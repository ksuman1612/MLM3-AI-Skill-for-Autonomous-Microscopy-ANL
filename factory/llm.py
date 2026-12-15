"""The LLM behind the factory. One function, so another model (ALCF, API) can replace it."""
import json
import subprocess
import tempfile
import time


def claude(system: str, prompt: str, model: str = "opus") -> dict:
    """One isolated call of the Claude Code CLI: no tools, no settings, no project files, run in an empty folder."""
    t = time.time()
    with tempfile.TemporaryDirectory() as empty:
        p = subprocess.run(["claude", "-p", "--model", model, "--system-prompt", system, "--tools", "", "--setting-sources", "",
                            "--strict-mcp-config", "--disable-slash-commands", "--no-session-persistence",
                            "--output-format", "json"], input=prompt, capture_output=True, text=True, cwd=empty, timeout=1200)
    if p.returncode:
        raise RuntimeError("claude failed: " + (p.stderr or p.stdout)[-600:])
    r = json.loads(p.stdout)
    if r.get("is_error"):
        raise RuntimeError("claude error: " + str(r.get("result"))[:600])
    u = r.get("usage", {})
    return {"text": r["result"], "seconds": round(time.time() - t, 1), "models": list(r.get("modelUsage", {})),
            "input_tokens": sum(u.get(k, 0) for k in ("input_tokens", "cache_creation_input_tokens", "cache_read_input_tokens")),
            "output_tokens": u.get("output_tokens", 0), "list_price_usd": r.get("total_cost_usd")}
