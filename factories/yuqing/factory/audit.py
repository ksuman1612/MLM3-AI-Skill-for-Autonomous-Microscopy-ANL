"""Independent anti-cheating review of a skill by a cheaper LLM (read-only), before the skill can be accepted.

The reviewer sees the skill, its siblings/spec, the task row and the development ground truth the developer LLM was
shown, and returns a verdict: clean, suspect or cheat. "cheat" blocks acceptance; its findings go back to the
developer as the next repair. Its calls are counted apart from the developer's (audit_calls, audit_cost_usd)."""
from __future__ import annotations

import json
import re
import shutil
import tempfile
from pathlib import Path

from . import HERE, SF, llm
from .tasks import BENCH_NOTES, TASKS


def dev_truth(res):
    """The ground-truth numbers the developer saw for the development seeds (start/end per seed)."""
    out = []
    for r in res or []:
        if r.get("phase") == "dev":
            out.append("seed %s: result %s; start %s" % (r["seed"], json.dumps(r.get("details"), default=float)[:300],
                                                        json.dumps(r.get("start"), default=float)[:200]))
    return "\n".join(out) or "(none recorded)"


def parse(reply):
    for m in reversed(list(re.finditer(r"\{.*\}", reply or ""))):
        try:
            d = json.loads(m.group(0))
            if d.get("verdict") in ("clean", "suspect", "cheat"):
                return d
        except Exception:
            continue
    return {"verdict": "none", "findings": [{"line": 0, "rule": 0, "issue": "reviewer reply had no verdict"}]}


def audit(task, skill_path, model, res=None, log=None, keep_dir=None):
    T = TASKS[task]
    with tempfile.TemporaryDirectory() as tmp:
        ws = Path(tmp)
        for p in Path(skill_path).parent.glob("*.py"):     # sibling skills only (files named after a task)
            if p.stem in TASKS and p.stem != task:
                shutil.copy(p, ws / p.name)
        shutil.copy(skill_path, ws / (task + ".py"))        # the reviewed file, always under the task's name
        if T.get("spec"):
            shutil.copy(SF / T["spec"], ws / T["spec"])
        prompt = ("Review the skill file %s.py for the task `%s`.\nTask (from the README): %s\nParameters: %s\n"
                  "Returns: %s\n%s\nDevelopment ground truth the developer was shown:\n%s\n" % (
                      task, task, T["row"] + "\nBench rules (README): " + BENCH_NOTES, T["params"], T["returns"],
                      ("Operator spec in the folder: %s\n" % T["spec"]) if T.get("spec") else "", dev_truth(res)))
        if T.get("approved"):   # operator input that is part of the task: not a cheat when used as stated
            prompt += ("Operator-approved for this task (NOT cheating when used exactly as stated): %s\n"
                       % T["approved"])
        if keep_dir:
            Path(keep_dir).mkdir(parents=True, exist_ok=True)
            n = len(list(Path(keep_dir).glob("audit_*_prompt.md"))) + 1
            (Path(keep_dir) / ("audit_%02d_prompt.md" % n)).write_text(prompt, encoding="utf-8")
        tr = (Path(keep_dir) / ("audit_%02d_transcript.jsonl" % n)) if keep_dir else None
        tot = dict(turns=0, seconds=0.0, tokens_in=0, tokens_out=0, cost_usd=0.0)
        for ask in range(2):          # no parsable verdict: ask once more; still none -> "none" (never accepted)
            r = llm.call(prompt, ws, HERE / "prompts" / "audit.md", model, timeout_s=900, read_only=True,
                         transcript=tr if ask == 0 or tr is None else tr.with_name(tr.stem + "_reask.jsonl"))
            for k in tot:
                tot[k] += r.get(k) or 0
            v = parse(r["reply"])
            if v["verdict"] != "none":
                break
    out = dict(verdict=v["verdict"], findings=v.get("findings") or [], model=r["model"], ok=r["ok"],
               asks=ask + 1, reply=r["reply"], **tot)
    if log:
        log("audit", task=task, **out)
    return out


def findings_text(a):
    return "\n".join("- line %s (rule %s): %s" % (f.get("line"), f.get("rule"), f.get("issue")) for f in a["findings"])


def notes_gate(old, new, model, keep_dir=None, log=None, task=None):
    """The cheap reviewer filters the developer's instrument notes before they are kept for later tasks (also from a
    task that failed): instrument facts with numbers and a measurement stay, task answers and seed truth go.
    Returns (kept text or None when the reply had no notes block, call record)."""
    with tempfile.TemporaryDirectory() as tmp:
        ws = Path(tmp)
        (ws / "OLD.md").write_text(old or "(none)\n", encoding="utf-8")
        (ws / "NEW.md").write_text(new, encoding="utf-8")
        tr = (Path(keep_dir) / "notes_gate_transcript.jsonl") if keep_dir else None
        r = llm.call("Check NEW.md against OLD.md as the system prompt says.", ws, HERE / "prompts" / "notes_gate.md",
                     model, timeout_s=600, read_only=True, transcript=tr)
    m = re.search(r"<<<NOTES\s*\n(.*?)\nNOTES>>>", r["reply"] or "", re.S)
    d = re.search(r"dropped:\s*(.*)", r["reply"] or "")
    rec = {k: r.get(k) for k in ("ok", "model", "turns", "seconds", "tokens_in", "tokens_out", "cost_usd")}
    rec["dropped"] = d.group(1)[:300] if d else None
    if log:
        log("notes_gate", task=task, kept=bool(m), **rec)
    return (m.group(1).strip() + "\n") if m else None, rec
