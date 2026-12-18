"""LLM access of the stateless mode (Suman Kumari): Claude through the Anthropic Messages API, with call/token
accounting and a prompt/response log. `anthropic` is imported inside ClaudeLLM, so every other mode and the
self-test work without the package.

Credentials come only from the user's own environment, never from files in this repository:
  - ANTHROPIC_API_KEY (your own key from the Anthropic Console), or an `ant auth login` profile, which the SDK finds.
  - Optional, for a lab gateway that speaks the same API: ANTHROPIC_BASE_URL. Without a key, the Argonne Argo
    gateway is used with the login name as its credential (only when ANTHROPIC_BASE_URL contains "argoapi").
A key is never sent to the Argo gateway: with ANTHROPIC_API_KEY set, an Argo base URL is ignored.

ClaudeCLI is the second route: the Claude Code CLI (`claude -p`), on the user's own subscription login, called the
way factory/llm.py calls it. Select it with `--llm cli`; it is the default when no key is set (see `resolve`).
"""
from __future__ import annotations

import base64
import json
import os
import re
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

FALLBACK_BETA = "server-side-fallback-2026-07-01"


class LLMError(RuntimeError):
    pass


def _key_from_windows_user_env():
    """A key saved with `setx ANTHROPIC_API_KEY ...` is in the Windows user environment but not in processes started
    before it was set; read it from there if the process environment has none (an `ant auth login` profile on disk
    is found by the SDK itself)."""
    import os
    if os.environ.get("ANTHROPIC_API_KEY") or os.name != "nt":
        return
    try:
        import winreg
        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, "Environment") as k:
            val, _ = winreg.QueryValueEx(k, "ANTHROPIC_API_KEY")
        if val:
            os.environ["ANTHROPIC_API_KEY"] = val
    except OSError:
        pass


class _Base:
    def __init__(self, log_path: Path):
        self.log_path = log_path
        self.calls = 0
        self.failed_calls = 0
        self.tokens = {"input": 0, "output": 0, "cache_read": 0, "cache_write": 0}
        self.seconds = 0.0

    def _record(self, tag, usage, dt, stop_reason, model):
        self.calls += 1
        self.seconds += dt
        for k in self.tokens:
            self.tokens[k] += usage.get(k, 0)
        with open(self.log_path, "a", encoding="utf-8") as f:
            f.write(json.dumps({"call": self.calls, "tag": tag, "model": model, "seconds": round(dt, 1),
                                "stop_reason": stop_reason, **usage}) + "\n")

    def _record_failure(self, tag, dt, error):
        """A call that failed in transit (retried or not): logged and counted apart from completed calls."""
        self.failed_calls += 1
        self.seconds += dt
        with open(self.log_path, "a", encoding="utf-8") as f:
            f.write(json.dumps({"call": None, "tag": tag, "failed": True, "seconds": round(dt, 1),
                                "error": error}) + "\n")

    def stats(self) -> dict:
        return {"llm_calls": self.calls, "llm_failed_calls": self.failed_calls, "tokens": dict(self.tokens),
                "llm_seconds": round(self.seconds, 1)}


class ClaudeLLM(_Base):
    STREAM_ATTEMPTS = 3
    def __init__(self, model: str, effort: str, max_tokens: int, log_path: Path):
        super().__init__(log_path)
        import os

        import anthropic
        self.anthropic = anthropic
        import getpass
        _key_from_windows_user_env()
        base = os.environ.get("ANTHROPIC_BASE_URL", "")
        key = os.environ.get("ANTHROPIC_API_KEY", "")
        if "argoapi" in base and not key:
            # Argonne's Argo gateway: authenticated by the login name, from inside the lab network
            self.route = f"Argo gateway ({base})"
            self.client = anthropic.Anthropic(base_url=base, api_key=getpass.getuser())
        elif key:
            # the user's own key; an Argo base URL is ignored so the key never goes to the gateway
            url = base if base and "argoapi" not in base else "https://api.anthropic.com"
            self.route = f"Anthropic API ({url}, own key)"
            self.client = anthropic.Anthropic(api_key=key, base_url=url)
        else:
            self.route = f"Anthropic API ({base or 'api.anthropic.com'}, ant auth profile)"
            self.client = anthropic.Anthropic()
        self.model, self.effort, self.max_tokens = model, effort, max_tokens

    def ping(self) -> str:
        """One tiny request to check credentials and model access (a few tokens)."""
        try:
            msg = self.client.messages.create(model=self.model, max_tokens=16,
                                              messages=[{"role": "user", "content": "Reply with the word ok."}])
        except self.anthropic.AuthenticationError as e:
            raise LLMError("authentication failed: set ANTHROPIC_API_KEY to your own key (or run `ant auth login`)") from e
        except (self.anthropic.APIStatusError, self.anthropic.APIConnectionError) as e:
            raise LLMError(f"{type(e).__name__}: {getattr(e, 'message', e)}") from e
        return f"{self.route}: model {msg.model} answered {''.join(b.text for b in msg.content if b.type == 'text')!r}"

    def complete(self, system: str, content: list, tag: str) -> str:
        """One stateless call. The system prompt (rules + API reference + task brief) is identical for every call of
        a task, so it is cached; only the user turn (draft or repair context) changes."""
        t0 = time.time()
        for attempt in range(1, self.STREAM_ATTEMPTS + 1):
            try:
                with self.client.beta.messages.stream(
                    model=self.model,
                    max_tokens=self.max_tokens,
                    system=[{"type": "text", "text": system, "cache_control": {"type": "ephemeral"}}],
                    messages=[{"role": "user", "content": content}],
                    thinking={"type": "adaptive"},
                    output_config={"effort": self.effort},
                    betas=[FALLBACK_BETA],
                    fallbacks="default",      # on a policy decline the API re-runs the request on a fallback model
                ) as stream:
                    msg = stream.get_final_message()
                break
            except self.anthropic.AuthenticationError as e:
                raise LLMError("Claude API authentication failed: set ANTHROPIC_API_KEY to your own key "
                               "(or run `ant auth login`)") from e
            except self.anthropic.RateLimitError as e:
                raise LLMError(f"rate limited after retries: {e}") from e
            except (self.anthropic.APIStatusError, self.anthropic.APIConnectionError) as e:
                status = getattr(e, "status_code", None)
                # the SDK retries failed connections, but not a stream that drops partway (Argo reports those as
                # status 200 "incomplete chunked read"); 4xx other than 408/409 are not transient
                transient = status is None or status in (200, 408, 409) or status >= 500
                self._record_failure(tag, time.time() - t0, f"{type(e).__name__} {status}: {str(e)[:200]}")
                if not transient or attempt == self.STREAM_ATTEMPTS:
                    kind = f"Claude API error {status}" if status is not None else "network error"
                    raise LLMError(f"{kind}: {getattr(e, 'message', e)} (after {attempt} attempt(s))") from e
                time.sleep(15 * attempt)
                t0 = time.time()
        u = msg.usage
        usage = {"input": u.input_tokens, "output": u.output_tokens,
                 "cache_read": u.cache_read_input_tokens or 0, "cache_write": u.cache_creation_input_tokens or 0}
        self._record(tag, usage, time.time() - t0, msg.stop_reason, msg.model)
        if msg.stop_reason == "refusal":
            raise LLMError(f"model declined the request: {getattr(msg, 'stop_details', None)}")
        text = "".join(b.text for b in msg.content if b.type == "text")
        if msg.stop_reason == "max_tokens" and "```" not in text:
            raise LLMError("response hit max_tokens before any code")
        return text


class ClaudeCLI(_Base):
    """One isolated `claude -p` call per complete(): no settings, no MCP, no session. A prompt with images gets them
    as PNG files in a fresh folder inside the run folder, named in the prompt text; that folder is the CLI's working
    folder and the only place its single tool, Read, may read. A text-only prompt runs with no tools at all."""
    TIMEOUT_S = 1200

    def __init__(self, model: str, effort: str, max_tokens: int, log_path: Path):
        super().__init__(log_path)
        self.exe = shutil.which("claude")                       # which() also finds claude.cmd on Windows
        if not self.exe:
            raise LLMError("Claude Code is not installed or not on the PATH: https://claude.com/claude-code")
        self.route = "Claude Code CLI (subscription login)"
        self.model, self.effort, self.max_tokens = model, effort, max_tokens   # the CLI has no max-tokens option
        self.list_price_usd = 0.0

    def command(self, system_args: list, with_images: bool) -> list:
        tools = ["--tools", "Read", "--allowedTools", "Read(./**)"] if with_images else ["--tools", ""]
        return [self.exe, "-p", "--model", self.model, *(["--effort", self.effort] if self.effort else []), *system_args,
                *tools, "--setting-sources", "", "--strict-mcp-config", "--disable-slash-commands",
                "--no-session-persistence", "--output-format", "json"]

    def _prompt(self, content: list, folder: Path) -> tuple[str, int]:
        parts, n = [], 0
        for b in content:
            if b["type"] == "text":
                parts.append(b["text"])
                continue
            n += 1
            name = f"image{n}.png"
            folder.mkdir(parents=True, exist_ok=True)
            (folder / name).write_bytes(base64.standard_b64decode(b["source"]["data"]))
            parts.append(f"[image {n}: the PNG file `{name}` in your working folder; open it with the Read tool]")
        return "\n\n".join(parts), n

    def complete(self, system: str, content: list, tag: str) -> str:
        t0 = time.time()
        folder = self.log_path.parent / "cli_inputs" / f"call{self.calls + self.failed_calls + 1:02d}_{tag}"
        prompt, n_images = self._prompt(content, folder)
        with tempfile.TemporaryDirectory() as empty, tempfile.TemporaryDirectory() as other:
            system_args = ["--system-prompt", system]
            if os.name == "nt":                                 # a Windows command line cannot carry many lines
                file = os.path.join(other, "system.md")
                with open(file, "w", encoding="utf-8") as f:
                    f.write(system)
                system_args = ["--system-prompt-file", file]
            try:
                p = subprocess.run(self.command(system_args, n_images > 0), input=prompt, capture_output=True,
                                   text=True, encoding="utf-8", cwd=str(folder) if n_images else empty,
                                   timeout=self.TIMEOUT_S)
            except subprocess.TimeoutExpired as e:
                self._record_failure(tag, time.time() - t0, f"timeout after {self.TIMEOUT_S} s")
                raise LLMError(f"claude CLI timed out after {self.TIMEOUT_S} s") from e
        if p.returncode:
            self._record_failure(tag, time.time() - t0, (p.stderr or p.stdout)[-300:])
            raise LLMError("claude CLI failed: " + (p.stderr or p.stdout)[-600:])
        try:
            r = json.loads(p.stdout)
        except json.JSONDecodeError as e:
            self._record_failure(tag, time.time() - t0, "reply was not JSON")
            raise LLMError("claude CLI reply was not JSON: " + p.stdout[-300:]) from e
        if r.get("is_error"):
            self._record_failure(tag, time.time() - t0, str(r.get("result"))[:300])
            raise LLMError("claude CLI error: " + str(r.get("result"))[:600])
        u = r.get("usage") or {}
        usage = {"input": u.get("input_tokens", 0), "output": u.get("output_tokens", 0),
                 "cache_read": u.get("cache_read_input_tokens", 0), "cache_write": u.get("cache_creation_input_tokens", 0),
                 "list_price_usd": r.get("total_cost_usd"), "images": n_images}
        self.list_price_usd += r.get("total_cost_usd") or 0.0
        self._record(tag, usage, time.time() - t0, r.get("stop_reason") or r.get("subtype"),
                     ",".join(r.get("modelUsage") or {}) or self.model)
        return r.get("result") or ""

    def stats(self) -> dict:
        return {**super().stats(), "list_price_usd": round(self.list_price_usd, 4)}


def resolve(name: str | None) -> str:
    """`api` or `cli` for `--llm api|cli|auto`. auto/unset: the API when a key or Argo gateway is set, else the CLI."""
    if name in (None, "", "auto"):
        _key_from_windows_user_env()
        api = os.environ.get("ANTHROPIC_API_KEY") or "argoapi" in os.environ.get("ANTHROPIC_BASE_URL", "")
        name = "api" if api else "cli"
    if name not in ("api", "cli"):
        raise ValueError(f"unknown LLM backend {name!r}: use api or cli")
    return name


def text_block(text: str) -> dict:
    return {"type": "text", "text": text}


def image_block(png: Path) -> dict:
    return {"type": "image", "source": {"type": "base64", "media_type": "image/png",
                                        "data": base64.standard_b64encode(Path(png).read_bytes()).decode()}}


_CODE = re.compile(r"```(?:python|py)?\s*\n(.*?)```", re.S)


def extract_code(text: str) -> tuple[str | None, str]:
    """(last python code block, the prose before it = the LLM's diagnosis)."""
    blocks = list(_CODE.finditer(text))
    if not blocks:
        return None, text.strip()
    last = blocks[-1]
    return last.group(1).strip() + "\n", text[: last.start()].strip()
