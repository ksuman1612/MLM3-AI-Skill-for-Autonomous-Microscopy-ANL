"""Lessons: general knowledge from repeated failures, proposed for the primer. Separate from the development loop.

    pixi run python -m factory.lessons collect                    # logs -> lessons/records.jsonl (no LLM)
    pixi run python -m factory.lessons propose [--min-support 3]  # records -> lessons/proposals.md (2 LLM calls)

Why it is built this way (operator, 2026-12-17): the LLM should learn from several failures why something was wrong,
and keep the principle as general knowledge, not the cases.

1. collect: one record per failed attempt on a DEVELOPMENT seed (what happened + the developer's diagnosis in its
   repair reply) and per reviewer finding. Held-out and final runs are never read into a record: the developer gets
   only their pass count, and learning from them would make them seen.
2. generalise (one LLM call): group the records by cause; a cause counts only with at least --min-support records
   from more than one task or run; write each as principle + check, without numbers, names or cases.
3. Code checks each proposal: the cited records exist and reach the support, no digit, no task / specimen /
   software / instrument name, length.
4. gate (one cheaper LLM call): sees the candidate text and the primer only, not the records, and keeps a line only
   if it is general, leaks nothing, is usable, new and correct.
5. lessons/proposals.md lists what passed, with its support. Nothing enters the primer here: the operator decides.
   The records stay in lessons/ and are never copied into a developer's workspace.
"""
from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path

from . import HERE, SF, llm

LESSONS = SF / "lessons"
RECORDS = LESSONS / "records.jsonl"
BANNED = ("seed", "tem_autofocus", "eucentric_height", "center_c2", "find_particles", "raster_count", "holey carbon",
          "mgo", "zno", "autoscript", "talos", "titan", "twin", "simulator", "factory", "bench", "skill")
MAX_WORDS = 35


def _log(event, **kw):
    LESSONS.mkdir(exist_ok=True)
    with open(LESSONS / "log.jsonl", "a", encoding="utf-8") as f:
        f.write(json.dumps(dict(event=event, time=time.strftime("%Y-%m-%d %H:%M:%S"), **kw), default=str) + "\n")


def _short(d, n=260):
    """Check details of a failed run, numbers rounded, for the record."""
    if isinstance(d, dict):
        d = {k: (round(v, 3) if isinstance(v, float) else v) for k, v in d.items()
             if k not in ("organisers_check", "reference_state", "hidden_stage_offset_nm", "diagnostics")}
    return json.dumps(d, default=str)[:n]


def collect(runs_dir=None):
    """Failure records from every factory run log. Only phase 'dev' runs and reviewer findings are read."""
    runs_dir = Path(runs_dir or SF / "factory_runs")
    recs = []
    for f in sorted(runs_dir.glob("**/log.jsonl")):
        events = [json.loads(l) for l in f.read_text(encoding="utf-8").splitlines() if l.strip()]
        start = next((e for e in events if e.get("event") == "start"), None)
        if not start:
            continue
        run, version = str(f.parent.relative_to(runs_dir)), start.get("version")
        fails, findings = [], None
        for e in events:
            ev, task = e.get("event"), e.get("task") or start.get("name")
            if ev == "twin_run" and e.get("phase") == "dev" and not e.get("ok"):
                fails.append(e)
            elif ev == "audit" and e.get("verdict") in ("suspect", "cheat"):
                findings = e
                recs.append(dict(run=run, version=version, task=task, kind="reviewer_finding", seeds=[],
                                 what="reviewer verdict %s: %s" % (e["verdict"], "; ".join(
                                     str(x.get("issue"))[:300] for x in (e.get("findings") or [])[:3])),
                                 diagnosis=(e.get("reply") or "")[:900]))
            elif ev == "llm_call":
                if e.get("kind") == "repair" and e.get("ok") and e.get("reply") and (fails or findings):
                    # the diagnosis of the failures since the previous call (dev seeds only; a repair after a
                    # held-out failure has no dev failure in front of it and is skipped)
                    if fails:
                        recs.append(dict(run=run, version=version, task=task, kind="dev_failure",
                                         seeds=sorted({x.get("seed") for x in fails}),
                                         what=" | ".join("result %s%s" % (_short(x.get("details")), (
                                             ", error: " + str(x["error"])[:200]) if x.get("error") else "")
                                             for x in fails[-3:]),
                                         diagnosis=e["reply"][:1400]))
                fails, findings = [], None
    for i, r in enumerate(recs, 1):
        r["id"] = "r%03d" % i
    LESSONS.mkdir(exist_ok=True)
    RECORDS.write_text("".join(json.dumps(r) + "\n" for r in recs), encoding="utf-8")
    kinds = {k: sum(r["kind"] == k for r in recs) for k in ("dev_failure", "reviewer_finding")}
    _log("collect", records=len(recs), **kinds, tasks=sorted({r["task"] for r in recs}),
         versions=sorted({str(r["version"]) for r in recs}))
    return recs


def records_md(recs):
    """What the generaliser reads: no seed numbers, no run names."""
    out = ["# Failure records\n"]
    for r in recs:
        out.append("## %s (%s, task %s, factory version %s)\nWhat happened: %s\n\nDiagnosis: %s\n" % (
            r["id"], r["kind"].replace("_", " "), r["task"], r["version"], r["what"], r["diagnosis"]))
    return "\n".join(out)


def _json_file(path):
    try:
        v = json.loads(Path(path).read_text(encoding="utf-8"))
        return v if isinstance(v, list) else None
    except (OSError, ValueError):
        return None


def code_check(p, by_id, min_support):
    """Reasons a proposal is rejected without an LLM (empty list = passes)."""
    why = []
    ids = [i for i in (p.get("records") or []) if i in by_id]
    if len(ids) < min_support:
        why.append("support %d < %d" % (len(ids), min_support))
    if len({(by_id[i]["run"], by_id[i]["task"]) for i in ids}) < 2:
        why.append("all records from one task of one run")
    for key in ("principle", "check"):
        t = str(p.get(key) or "")
        if not t.strip():
            why.append("no " + key)
        if re.search(r"\d", t):
            why.append(key + " contains a number")
        if len(t.split()) > MAX_WORDS:
            why.append(key + " longer than %d words" % MAX_WORDS)
        hit = [b for b in BANNED if b in t.lower()]
        if hit:
            why.append(key + " names " + ", ".join(hit))
    return why


def propose(min_support=3, model="claude-opus-5-5", gate_model="claude-sonnet-5-5", primer="prompts/tem_primer_v5.md"):
    recs = [json.loads(l) for l in RECORDS.read_text(encoding="utf-8").splitlines() if l.strip()]
    by_id = {r["id"]: r for r in recs}
    work = LESSONS / ("work_" + time.strftime("%Y%m%d-%H%M%S"))
    primer_text = (HERE / primer).read_text(encoding="utf-8")
    calls = []

    def ask(name, files, system, model_, what):
        ws = work / name
        ws.mkdir(parents=True)
        for fn, text in files.items():
            (ws / fn).write_text(text, encoding="utf-8")
        r = llm.call(what, ws, system, model_, timeout_s=1800, transcript=work / (name + "_transcript.jsonl"))
        rec = {k: r.get(k) for k in ("ok", "model", "turns", "seconds", "tokens_in", "tokens_in_cached", "tokens_out",
                                     "cost_usd", "timed_out")}
        calls.append(dict(step=name, **rec))
        _log("llm_call", step=name, reply=(r.get("reply") or "")[:300], **rec)
        return ws

    sysp = work / "generalise_system.md"
    work.mkdir(parents=True)
    sysp.write_text((HERE / "prompts" / "lessons_generalise.md").read_text(encoding="utf-8").replace("{MIN_SUPPORT}", str(min_support)), encoding="utf-8")
    ws = ask("generalise", {"RECORDS.md": records_md(recs), "PRIMER.md": primer_text}, sysp, model,
             "Do what the system prompt says with RECORDS.md and PRIMER.md.")
    proposals = _json_file(ws / "PROPOSALS.json") or []
    for p in proposals:
        p["code_reject"] = code_check(p, by_id, min_support)
    cands = [p for p in proposals if not p["code_reject"]]
    if cands:
        md = "\n".join("%d. Principle: %s\n   Check: %s\n" % (i, p["principle"], p["check"]) for i, p in enumerate(cands, 1))
        ws = ask("gate", {"CANDIDATES.md": md, "PRIMER.md": primer_text}, HERE / "prompts" / "lessons_gate.md",
                 gate_model, "Do what the system prompt says with CANDIDATES.md and PRIMER.md.")
        verdicts = {v.get("n"): v for v in (_json_file(ws / "VERDICTS.json") or []) if isinstance(v, dict)}
        for i, p in enumerate(cands, 1):
            v = verdicts.get(i) or {}
            p["gate_keep"], p["gate_reason"] = bool(v.get("keep")), v.get("reason") or "no verdict from the gate"
    kept = [p for p in cands if p.get("gate_keep")]

    def support(p):
        ids = [i for i in p.get("records") or [] if i in by_id]
        return "%d records, tasks: %s, versions: %s" % (len(ids), ", ".join(sorted({by_id[i]["task"] for i in ids})),
                                                        ", ".join(sorted({str(by_id[i]["version"]) for i in ids})))
    lines = ["# Primer proposals from repeated failures (%s)\n" % time.strftime("%Y-%m-%d %H:%M"),
             "Not in the primer. The operator decides which lines to add. Made by `factory.lessons` from %d failure "
             "records (development seeds and reviewer findings only), primer `%s`, at least %d records per cause.\n"
             % (len(recs), primer, min_support),
             "## Passed the code checks and the gate (%d)\n" % len(kept)]
    for p in kept:
        lines.append("- %s %s\n  - cause: %s\n  - support: %s (%s)\n  - gate: %s\n" % (
            p["principle"], p["check"], p.get("cause"), support(p), " ".join(p.get("records") or []), p["gate_reason"]))
    lines.append("## Rejected (%d)\n" % (len(proposals) - len(kept)))
    for p in proposals:
        if p not in kept:
            lines.append("- %s %s\n  - rejected: %s\n  - support: %s\n" % (
                p.get("principle"), p.get("check"),
                "; ".join(p["code_reject"]) if p["code_reject"] else "gate: " + str(p.get("gate_reason")), support(p)))
    lines.append("## Cost\n")
    for c in calls:
        lines.append("- %s: %s, %s turns, %s tokens in (%s cached), %s tokens out, %s USD, %s s" % (
            c["step"], c["model"], c["turns"], c["tokens_in"], c["tokens_in_cached"], c["tokens_out"], c["cost_usd"],
            c["seconds"]))
    (LESSONS / "proposals.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (work / "proposals.json").write_text(json.dumps(proposals, indent=1), encoding="utf-8")
    _log("propose", records=len(recs), proposed=len(proposals), passed_code=len(cands), kept=len(kept), work=str(work))
    return proposals, kept, calls


def main(argv=None):
    ap = argparse.ArgumentParser(prog="factory.lessons", description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("collect", help="failure records from the run logs (no LLM)")
    p = sub.add_parser("propose", help="generalise the records into primer proposals (2 LLM calls)")
    p.add_argument("--min-support", type=int, default=3, help="records a cause needs (default 3)")
    p.add_argument("--model", default="claude-opus-5-5")
    p.add_argument("--gate-model", default="claude-sonnet-5-5")
    p.add_argument("--primer", default="prompts/tem_primer_v5.md")
    a = ap.parse_args(argv)
    if a.cmd == "collect":
        recs = collect()
        print("%d records -> %s" % (len(recs), RECORDS))
        for k in ("dev_failure", "reviewer_finding"):
            print("  %s: %d" % (k, sum(r["kind"] == k for r in recs)))
        for t in sorted({r["task"] for r in recs}):
            print("  %s: %d" % (t, sum(r["task"] == t for r in recs)))
    else:
        proposals, kept, calls = propose(a.min_support, a.model, a.gate_model, a.primer)
        print("%d proposed, %d kept -> %s" % (len(proposals), len(kept), LESSONS / "proposals.md"))


if __name__ == "__main__":
    main()
