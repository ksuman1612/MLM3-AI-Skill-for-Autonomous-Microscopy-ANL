"""Evaluate the prompts, not the skills: which version of system.md + api.md gets a working skill with the least effort?

    python -m factory.prompt_eval                                            # table of all logged runs, no LLM call
    python -m factory.prompt_eval TASK --prompts A B --repeats 2 --calls 1   # new runs; costs at most A,B x repeats x calls LLM calls

A and B are folders with system.md and api.md. Prompts are compared on train and validation seeds only. The exam is never used here,
because choosing prompts on it would leak it. LLM output varies from run to run: one run per prompt shows nothing certain."""
import argparse
import json
from pathlib import Path

from . import loop


def measure(d):
    """What one run says about its prompts."""
    tries = [v for v in d["versions"] if v["version"] != "v00"]
    working = next((v for v in tries if v.get("validation_rate") == 1), None)
    n = int(working["version"][1:]) if working else None             # the version number is the number of LLM calls so far
    return {"task": d["task"], "prompts": d.get("prompts", {}).get("id", "not logged"), "repair": any(v["version"] == "v00" for v in d["versions"]),
            "refused": sum(bool(v["problems"]) for v in tries), "drafts": len(tries), "experiments": len(d.get("experiments", [])),
            "first": tries[0].get("train") if tries else None, "calls": n,
            "tokens": sum(c["output_tokens"] for c in d["llm_calls"][:n]) if n else None, "twin_min": d["twin_seconds"] / 60}


def table(rows):
    print("| Task | Prompts | Start | Experiments | Drafts (refused) | First draft, train score | LLM calls to a working skill | Output tokens to it | Twin time |")
    print("|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        print("| `%s` | %s | %s | %d | %d (%d) | %s | %s | %s | %.0f min |" % (
            r["task"], r["prompts"], "repair" if r["repair"] else "from nothing", r["experiments"], r["drafts"], r["refused"],
            "not run" if r["first"] is None else "%.3f" % r["first"], r["calls"] or "none worked",
            format(r["tokens"], ",") if r["tokens"] else "-", r["twin_min"]))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Compare prompt versions.")
    ap.add_argument("task", nargs="?")
    ap.add_argument("--prompts", nargs="+", default=[str(loop.PROMPTS)])
    ap.add_argument("--repeats", type=int, default=1)
    ap.add_argument("--calls", type=int, default=1)
    ap.add_argument("--experiments", type=int, default=0)
    ap.add_argument("--model", default="opus")
    ap.add_argument("--port", type=int, default=7530)
    ap.add_argument("--knowledge", action=argparse.BooleanOptionalAction, default=True, help="with or without the knowledge base")
    a = ap.parse_args()
    if a.task:
        print("at most %d LLM calls" % (len(a.prompts) * a.repeats * a.calls), flush=True)
        ledgers = []
        for _ in range(a.repeats):
            for p in a.prompts:
                f = loop.Factory(a.task, dict(calls=a.calls, model=a.model, port=a.port, experiments=a.experiments, knowledge=a.knowledge), p, exam=False)
                f.build()
                ledgers.append(f.ledger)
    else:
        ledgers = [json.loads(f.read_text(encoding="utf-8")) for f in sorted((loop.ROOT / "results").glob("*/*/ledger.json"))]
    table([measure(d) for d in ledgers])
