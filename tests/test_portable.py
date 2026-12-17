"""The factory must run on Windows, Linux and macOS: scan our Python code for POSIX-only or Mac-only spots.

Uses ast, so comments and docstrings never trigger a finding. Run: pytest tests/test_portable.py
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DIRS = ["factory", "factories", "evaluation", "skills", "reference", "tests"]   # recursive, so factory/modes/ too
POSIX_MODULES = {"fcntl", "resource", "pwd", "grp", "termios"}
POSIX_ATTRS = {"alarm": "signal.alarm", "SIGALRM": "SIGALRM", "fork": "os.fork", "setsid": "os.setsid"}
KILLPG_OK = {"factory/twin.py",                     # there killpg sits behind an `os.name == "nt"` branch
             "factories/yuqing/factory/llm.py"}     # same branch, same taskkill fallback
MAC_ONLY = "caff" + "einate"                        # split so this file does not flag itself
FIXED_PATH = re.compile(r"^(/tmp/|/Users/|/home/|[A-Za-z]:[\\/])")
# Findings another lane is fixing right now, as "path:line: what". Remove an entry once it is fixed.
PENDING = set()


def _files():
    found = {f for d in DIRS if (ROOT / d).is_dir() for f in (ROOT / d).rglob("*.py")}
    return sorted(f for f in found if "__pycache__" not in f.parts)


def _is_text_mode(call, mode_pos):
    """True when an open-like call opens a text file: mode absent, or a str literal without 'b'."""
    mode = next((k.value for k in call.keywords if k.arg == "mode"), None)
    if mode is None and len(call.args) > mode_pos:
        mode = call.args[mode_pos]
    if mode is None:
        return True
    if isinstance(mode, ast.Constant) and isinstance(mode.value, str):
        return "b" not in mode.value
    return True                                     # a computed mode: ask for encoding= to be safe


def _check_call(call):
    """Return a message for open()/Path.open/read_text/write_text without encoding=, else None."""
    if any(k.arg == "encoding" for k in call.keywords):
        return None
    f = call.func
    if isinstance(f, ast.Name) and f.id == "open" and _is_text_mode(call, 1):
        return "open() in text mode without encoding="
    if isinstance(f, ast.Attribute):
        if f.attr in ("read_text", "write_text"):
            return f"{f.attr}() without encoding="
        # Path(...).open(...): only flag when the receiver is clearly a path, so Image.open etc. are not caught
        if f.attr == "open" and _looks_like_path(f.value) and _is_text_mode(call, 0):
            return "Path.open() in text mode without encoding="
    return None


def _looks_like_path(node):
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "Path":
        return True
    return isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div)


def _docstrings(tree):
    owners = (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)
    return {id(n.body[0].value) for n in ast.walk(tree) if isinstance(n, owners) and n.body
            and isinstance(n.body[0], ast.Expr) and isinstance(n.body[0].value, ast.Constant)}


def _scan(path):
    rel = path.relative_to(ROOT).as_posix()
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=rel)
    skip = _docstrings(tree)
    for node in ast.walk(tree):
        msg = None
        if id(node) in skip:
            continue
        if isinstance(node, ast.Import):
            bad = [a.name for a in node.names if a.name.split(".")[0] in POSIX_MODULES]
            msg = f"import of POSIX-only {bad[0]}" if bad else None
        elif isinstance(node, ast.ImportFrom) and (node.module or "").split(".")[0] in POSIX_MODULES:
            msg = f"import of POSIX-only {node.module}"
        elif isinstance(node, ast.ImportFrom) and node.module in ("os", "signal"):
            bad = [a.name for a in node.names if a.name in POSIX_ATTRS or a.name == "killpg"]
            msg = f"import of POSIX-only {node.module}.{bad[0]}" if bad else None
        elif isinstance(node, ast.Attribute) and node.attr in POSIX_ATTRS:
            msg = f"use of POSIX-only {POSIX_ATTRS[node.attr]}"
        elif isinstance(node, ast.Attribute) and node.attr == "killpg" and rel not in KILLPG_OK:
            msg = "use of POSIX-only os.killpg"
        elif isinstance(node, ast.keyword) and node.arg == "preexec_fn":
            msg = "preexec_fn= (POSIX-only; use start_new_session=True)"
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            if FIXED_PATH.match(node.value):
                msg = f"fixed path {node.value[:40]!r}"
            elif MAC_ONLY in node.value:
                msg = "macOS-only command " + MAC_ONLY
        elif isinstance(node, ast.Call):
            msg = _check_call(node)
        if msg:
            yield f"{rel}:{getattr(node, 'lineno', '?')}: {msg}"


def test_code_is_portable():
    findings = []
    for p in _files():
        findings += list(_scan(p))
    new = sorted(f for f in findings if f not in PENDING)
    assert not new, "non-portable code (file:line):\n  " + "\n  ".join(new)
    stale = sorted(PENDING - set(findings))
    assert not stale, "fixed, remove from PENDING:\n  " + "\n  ".join(stale)
