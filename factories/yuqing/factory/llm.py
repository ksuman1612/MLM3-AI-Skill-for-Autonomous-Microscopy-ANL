"""One LLM call = one headless Claude Code run (`claude -p --bare`) with the factory's own system prompt, file tools
only (no shell, no web, no subagents), in the task's workspace folder. The LLM edits the skill file there; every twin
run is made by the factory, never by the LLM. Returns what the call reports: tokens, turns, time, cost, model, and how
many times each tool was used. With `transcript`, the whole session (every message and tool call, as stream-json) is
kept in that file, also when the call times out, so the outer loop can see where turns and tokens went."""
from __future__ import annotations

import contextlib
import json
import os
import re
import shutil
import signal
import subprocess
import tempfile
import time
from pathlib import Path


# USD per million tokens (Anthropic list prices; checked against a reported call: 1.658 USD exactly). Used only to
# cost a call that was cut off before it reported its own cost.
PRICE_PER_MTOK = {
    "opus-5-5": {"input_tokens": 4.0, "cache_creation_input_tokens": 5.0, "cache_read_input_tokens": 0.20,
                 "output_tokens": 20.0},
    "sonnet-5-5": {"input_tokens": 2.0, "cache_creation_input_tokens": 2.5, "cache_read_input_tokens": 0.10,
                   "output_tokens": 10.0},
}


# Output tokens per character of streamed content (thinking + text + tool input), lowest ratio over the 16 finished
# calls of 2026-12-16/17 (range 0.53-0.73). The usage in streamed messages counts only each message's first tokens
# (a cut-off 253-turn call showed 1011 output tokens for 222k characters), so a cut-off call's output is estimated
# from its content with this ratio: still a lower bound.
OUT_TOKENS_PER_CHAR = 0.53


def stop_tree(p):
    """Stop the LLM call and everything it started, so no twin run of its keeps using the twin after the call ended.
    Same pattern as this repository's factory/twin.py: Windows has no process groups, so taskkill /T ends the tree;
    elsewhere the call runs in its own session and the group gets SIGTERM, then SIGKILL."""
    if os.name == "nt":
        subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], capture_output=True)
        with contextlib.suppress(subprocess.TimeoutExpired):
            p.wait(timeout=15)
        return
    for sig in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(p.pid, sig)
        except (ProcessLookupError, PermissionError):
            break
        try:
            p.wait(timeout=10)
            if sig == signal.SIGTERM:
                time.sleep(1)          # let children of the group exit too before the SIGKILL sweep
        except subprocess.TimeoutExpired:
            pass


class LLMUnavailable(RuntimeError):
    """The service refused the call (usage limit, no access). Not a bad draft: the run must stop, not count a failed
    attempt or accept a skill that was never reviewed."""


def call(prompt: str, workdir, system_prompt_file, model: str, timeout_s: int = 1500, read_only: bool = False,
         bash_allow: tuple = (), transcript=None, extra_tools: tuple = ()) -> dict:
    """read_only: the reviewer may only read files (no Write/Edit). bash_allow: the only shell commands allowed, as
    Claude Code permission patterns (e.g. "Bash(../tool:*)"); every other shell command is refused.
    extra_tools: further read-only tools (e.g. "Glob", "Grep")."""
    exe = shutil.which("claude") or "claude"
    allowed = (["Read"] if read_only else ["Read", "Write", "Edit"]) + list(extra_tools) + list(bash_allow)
    banned = ([] if bash_allow else ["Bash"]) + ["WebFetch", "WebSearch", "Agent", "NotebookEdit"] + (["Write", "Edit"] if read_only else [])
    # FACTORY_CLAUDE_BARE=0: without --bare, for a Claude Code subscription login (bare mode accepts only an API key
    # or a cloud provider). The default is unchanged.
    bare = ([] if os.environ.get("FACTORY_CLAUDE_BARE", "1" if os.environ.get("ANTHROPIC_API_KEY") else "0") == "0"
            else ["--bare"])                  # no key in the environment: use the subscription login
    cmd = [exe, "-p", *bare, "--output-format", "stream-json", "--verbose", "--model", model,
           "--system-prompt-file", str(system_prompt_file),
           "--allowedTools", *allowed, "--disallowedTools", *banned,
           "--permission-mode", "default" if read_only else "acceptEdits", "--no-session-persistence"]
    if transcript:
        out = Path(transcript)
    else:
        fd, name = tempfile.mkstemp(suffix=".jsonl")
        os.close(fd)
        out = Path(name)
    t0 = time.monotonic()           # on macOS this does not advance while the computer sleeps (same clock as timeout)
    w0 = time.time()                # wall clock, includes sleep
    d, timed_out = {}, False
    with open(out, "w", encoding="utf-8") as f:
        # own process group: on timeout the whole group is stopped, including twin runs the LLM started through
        # the tool, so none keeps using the twin after the call has ended
        p = subprocess.Popen(cmd, stdin=subprocess.PIPE, cwd=str(workdir), stdout=f, stderr=subprocess.DEVNULL,
                             text=True, start_new_session=True)
        try:
            p.communicate(input=prompt, timeout=timeout_s)
        except subprocess.TimeoutExpired:
            timed_out = True
        finally:
            stop_tree(p)
    tools, turns_seen, per_msg, chars = {}, 0, {}, 0
    for line in out.read_text(errors="replace", encoding="utf-8").splitlines():
        try:
            e = json.loads(line)
        except json.JSONDecodeError:
            continue
        if e.get("type") == "result":
            d = e
        elif e.get("type") == "assistant":
            turns_seen += 1
            msg = e.get("message") or {}
            if msg.get("usage"):
                per_msg[msg.get("id") or turns_seen] = msg["usage"]
            for c in msg.get("content") or []:
                if not isinstance(c, dict):
                    continue
                if c.get("type") == "tool_use":
                    tools[c.get("name")] = tools.get(c.get("name"), 0) + 1
                    chars += len(json.dumps(c.get("input")))
                else:
                    chars += len(c.get("text") or c.get("thinking") or "")
    if not transcript:
        out.unlink(missing_ok=True)
    estimated = False
    if timed_out or not d:
        # No result event (cut off): add up the usage of the messages that did arrive, so a timed-out call is not
        # counted as free. Output tokens in streamed messages are partial: estimated from the content instead.
        u = {k: sum(m.get(k) or 0 for m in per_msg.values()) for k in
             ("input_tokens", "cache_creation_input_tokens", "cache_read_input_tokens", "output_tokens")}
        u["output_tokens"] = max(u["output_tokens"], int(chars * OUT_TOKENS_PER_CHAR))
        p = next((v for k, v in PRICE_PER_MTOK.items() if k in model), None)
        cost = round(sum(u[k] * p[k] for k in u) / 1e6, 4) if p else None
        d = {"is_error": True, "usage": u, "total_cost_usd": cost,
             "result": "timeout after %d s" % timeout_s if timed_out else "no result event in the output"}
        estimated = True
    u = d.get("usage") or {}
    text = d.get("result") or ""
    if not timed_out and not (u.get("input_tokens") or u.get("output_tokens")) and re.search(
            r"usage (notice|limit)|access revoked|limit exceeded", text, re.I):
        raise LLMUnavailable("the LLM service refused the call (usage limit): " + " ".join(text.split())[:200])
    return {"ok": not d.get("is_error", True), "reply": (d.get("result") or "")[:2000],
            "model": ",".join((d.get("modelUsage") or {}).keys()) or model,
            "turns": d.get("num_turns") or turns_seen, "seconds": round(time.monotonic() - t0, 1),
            "wall_seconds": round(time.time() - w0, 1), "timed_out": timed_out,
            "tokens_in": (u.get("input_tokens") or 0) + (u.get("cache_creation_input_tokens") or 0)
            + (u.get("cache_read_input_tokens") or 0),
            "tokens_in_cached": u.get("cache_read_input_tokens") or 0,
            "tokens_out": u.get("output_tokens") or 0, "cost_usd": d.get("total_cost_usd"), "tools": tools,
            "transcript": str(out) if transcript else None, **({"cost_estimated": True} if estimated else {})}
