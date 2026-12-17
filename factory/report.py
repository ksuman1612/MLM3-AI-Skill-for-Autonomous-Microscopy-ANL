"""Summary table of all development runs, from results/<task>/<run>/ledger.json:  python -m factory.report > results/SUMMARY.md"""
import json

from .loop import ROOT

print("# Development runs\n\nMade by `python -m factory.report` from the `ledger.json` files. Twin time is the clock time of all tests on the\ntwin (start-up, preparation, skill runs, exam). It does not include waiting for the LLM.\n")
print("| Task | Run | Model | Iterations | Experiments | LLM calls | Output tokens | Twin time | Chosen | Final success (exam) | Exam score |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
FILES = sorted((ROOT / "results").glob("*/*/ledger.json"))
notes, totals = [], {}
for f in FILES:
    d = json.loads(f.read_text(encoding="utf-8"))
    calls, exam = d["llm_calls"], d.get("exam")
    tokens, minutes = sum(c["output_tokens"] for c in calls), d["twin_seconds"] / 60
    models = sorted({m for c in calls for m in c["models"]})
    new = [v for v in d["versions"] if v["version"] != "v00"]        # v00 is a skill given to the run, not an LLM attempt
    print("| `%s` | %s | %s | %d | %d | %d | %s | %.0f min | %s | %s | %s |" % (
        d["task"], f.parent.name, ", ".join(models), len(new), len(d.get("experiments", [])), len(calls), format(tokens, ","), minutes, d.get("chosen", "-"),
        "%.0f %%" % (100 * exam["rate"]) if exam else "-", "%.3f" % exam["score"] if exam else "-"))
    t = totals.setdefault(d["task"], [0, 0, 0, 0.0])
    for i, x in enumerate((len(new), len(calls), tokens, minutes)):
        t[i] += x
    notes.append("\n## `%s`, %s\n\n| Version | Rule checker | Train score | Validation pass rate | Stress pass rate |\n|---|---|---|---|---|" % (
        d["task"], f.parent.name))
    for v in d["versions"]:
        pct = lambda k: "%.0f %%" % (100 * v[k]) if k in v else "-"
        notes.append("| %s | %s | %s | %s | %s |" % (v["version"], "; ".join(v["problems"]) or "ok",
                     "%.3f" % v["train"] if "train" in v else "-", pct("validation_rate"), pct("stress_rate")))
    if "stress_exam" in d:
        notes.append("\nSpecimens never shown to the LLM: %.0f %% passed, mean %.1f s." % (
            100 * d["stress_exam"]["rate"], d["stress_exam"]["mean_seconds"]))
NAMES = {"tem_autofocus": "Autofocus", "eucentric_height": "Eucentric height", "center_c2_aperture": "C2 aperture",
         "find_particles": "Find particles", "raster_count": "Raster count"}
print("\n## What it cost per skill\n\n| Skill | Runs | LLM calls | of these experiments | Input tokens | Output tokens | List price | Waiting for the LLM | Twin time |")
print("|---|---|---|---|---|---|---|---|---|")
cost = {}
for f in FILES:
    d = json.loads(f.read_text(encoding="utf-8"))
    c = d["llm_calls"]
    row = [1, len(c), len(d.get("experiments") or []), sum(x["input_tokens"] for x in c), sum(x["output_tokens"] for x in c),
           sum(x["list_price_usd"] or 0 for x in c), sum(x["seconds"] for x in c) / 60, d["twin_seconds"] / 60]
    for key in (d["task"], "total"):
        cost[key] = [a + b for a, b in zip(cost.get(key, [0] * 8), row)]
for key in [*NAMES, "total"]:
    if key in cost:
        print("| %s | %d | %d | %d | %s | %s | $%.2f | %.0f min | %.0f min |" % (
            NAMES.get(key, "**Total**"), *cost[key][:3], format(cost[key][3], ","), format(cost[key][4], ","), *cost[key][5:]))
print("\nList price is what the calls would cost over the API. Not counted: work by hand on the twin, above all for find particles, and the "
      "official checks.\nfind_particles run 2 was scored with the hidden stage error taken out. That was not the official rule when it was made.")
print("\n".join(notes))
