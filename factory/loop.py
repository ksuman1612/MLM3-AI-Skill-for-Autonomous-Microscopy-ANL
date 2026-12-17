"""Skill factory: an LLM drafts a skill, the twin tests it, the evidence goes back, until it passes unseen seeds.

    python -m factory.loop tem_autofocus --calls 10

Train seeds are always shown to the LLM. Validation seeds are shown only once the skill fails on them. Stress
cases (other specimens, holes) come after validation. Instead of a skill, the LLM may send an experiment: a short file in the
same format, run on two train seeds, whose measurements come back before it writes the skill. Exam seeds and exam specimens are
run once, on the chosen version, and are never shown. Everything (prompts, replies, versions, evidence) is kept in runs/factory/."""
import argparse
import hashlib
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import yaml

from . import checker, knowledge, llm, twin
from .config import DEFAULTS, PROMPTS, ROOT, load_task

EXPERIMENT_SEEDS = [1, 2]                                            # train seeds only


def span(pair):
    return list(range(pair[0], pair[1] + 1))


def stress_cases(spec):
    """Each case is one seed with one change: another specimen, another tilt backlash, or a larger height error (Justin)."""
    seeds = span(spec["seeds"])
    return ([{"seed": s, "specimen": n} for n in spec.get("specimens", []) for s in seeds] +
            [{"seed": s, "backlash": str(b)} for b in spec.get("backlash", []) for s in seeds] +
            [{"seed": s, "z_offset_um": z} for z in spec.get("z_offset_um", []) for s in seeds])


def evidence(res, failures=3, passes=1, chars=700):
    """Compact, readable account of an evaluation for the LLM."""
    if res["load_error"]:
        return "The file could not be loaded:\n" + res["load_error"]
    out = ["pass rate %.2f, mean time %.1f s, score %.3f" % (res["rate"], res["mean_seconds"], res["score"])]
    out += ["seed %s: %s, %.1f s, %d images, check %s" % (r["seed"], "pass" if r["ok"] else "FAIL", r["seconds"], len(r["images"]),
                                                          json.dumps(r["check"], default=str)) for r in res["runs"]]
    bad, good = [r for r in res["runs"] if not r["ok"]], [r for r in res["runs"] if r["ok"]]
    for r in bad[:failures] + good[:passes]:
        out.append("\n--- seed %s (%s): start %s\nreturned: %s" % (r["seed"], "pass" if r["ok"] else "FAIL", r["start"],
                                                                   json.dumps(r["returned"], default=str)[:chars]))
        if r["error"]:
            out.append("error:\n" + r["error"][-900:])
        if r.get("params"):
            out.append("parameters: " + json.dumps(r["params"]))
        if r.get("particles"):
            out.append("true particles (the skill cannot see them): " + json.dumps(r["particles"]))
        out.append("images in order (true values from the twin, which the skill cannot see):")
        out += ["  " + json.dumps(i) for i in r["images"][:30]]
    return "\n".join(out)


def closeness(res, key):
    """Minus the median final error (task key `error`), so that of two versions that score the same the closer one ranks higher."""
    e = sorted(abs(r["check"][key]) for r in res["runs"] if key and r["check"].get(key) is not None)
    return -e[len(e) // 2] if e else float("-inf")


class Factory:
    def __init__(self, task, overrides=None, prompts=PROMPTS, exam=True):
        """overrides: settings of config.DEFAULTS that differ for this run"""
        self.task, self.set = load_task(task, overrides)
        self.calls, self.model, self.port, self.experiments = (self.set[k] for k in ("calls", "model", "port", "experiments"))
        self.dir = ROOT / "runs" / "factory" / (time.strftime("%Y%m%d-%H%M%S-") + task)
        self.dir.mkdir(parents=True)
        self.ledger = {"task": task, "model": self.model, "settings": self.set, "llm_calls": [], "twin_seconds": 0.0, "versions": []}
        self.prompts, self.exam = Path(prompts), exam
        self.lessons = knowledge.section(task) if self.set["knowledge"] else ""
        self.system = (self.prompts / "system.md").read_text(encoding="utf-8")
        texts = [(self.prompts / n).read_text(encoding="utf-8") for n in ("system.md", "api.md")] + [self.lessons]
        self.ledger["prompts"] = {"id": hashlib.sha1("\0".join(texts).encode()).hexdigest()[:8], "folder": self.prompts.name}
        self.ledger["experiments"] = []
        shutil.copytree(self.prompts, self.dir / "prompts", ignore=shutil.ignore_patterns(".*"))   # which prompt made which skill
        shutil.copy(ROOT / "tasks" / (task + ".yaml"), self.dir / "prompts")

    def say(self, *a):
        print(time.strftime("%H:%M:%S"), *a, flush=True)

    def save(self):
        (self.dir / "ledger.json").write_text(json.dumps(self.ledger, indent=1, default=str), encoding="utf-8")

    def ask(self, prompt):
        n = len(self.ledger["llm_calls"]) + 1
        (self.dir / ("call%02d_prompt.md" % n)).write_text(prompt, encoding="utf-8")
        r = llm.claude(self.system, prompt, self.model, self.set["effort"])
        (self.dir / ("call%02d_reply.md" % n)).write_text(r["text"], encoding="utf-8")
        self.ledger["llm_calls"].append({k: v for k, v in r.items() if k != "text"})
        self.save()
        blocks = re.findall(r"```(python|experiment)\n(.*?)```", r["text"], re.S)
        why = r["text"].split("```")[0].strip()
        self.say("LLM call %d: %.0f s, %d tokens out. %s" % (n, r["seconds"], r["output_tokens"], why[:500].replace("\n", " ")))
        return blocks[-1] if blocks else ("python", "")

    def budget(self):
        left = self.calls - len(self.ledger["llm_calls"])
        tries = min(self.experiments - len(self.ledger["experiments"]), left - 1)        # the last call must be a skill
        return tries, "\n\n# Budget\nReplies left, including this one: %d. Experiments you may still run: %d.%s" % (
            left, max(tries, 0), "" if tries > 0 else " Reply with the complete skill in a ```python block.")

    def experiment(self, code):
        """Run the LLM's own measurement on train seeds; return what it found, as text for the next messages."""
        name = "e%02d" % len(self.ledger["llm_calls"])
        path = self.dir / name / (self.task["name"] + ".py")
        path.parent.mkdir()
        path.write_text(code, encoding="utf-8")
        problems = checker.check(code)
        self.ledger["experiments"].append({"experiment": name, "problems": problems})
        if problems:
            self.say("  %s rejected by the rule checker: %s" % (name, problems[:4]))
            found = "Not run, the rule checker refused it:\n" + "\n".join(problems)
        else:
            found = evidence(self.test(path, EXPERIMENT_SEEDS, "experiment"), failures=2, passes=2, chars=7000)
        self.save()
        return "\n# Your experiment %s\n```python\n%s\n```\n\n## What it found\nAn experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.\n%s\n" % (
            name, code, found)

    def test(self, path, seeds, label):
        out = path.parent / ("%s_%s.json" % (path.parent.name, label))
        groups = {}                                  # one fresh twin per tilt-backlash setting: it lives in the twin's environment
        for c in seeds:
            groups.setdefault(c.get("backlash") if isinstance(c, dict) else None, []).append(c)
        parts = []
        for backlash, cases in groups.items():
            part, t = out if len(groups) == 1 else out.with_name("%s_backlash-%s.json" % (out.stem, backlash or "default")), time.time()
            with twin.fresh(self.port, self.dir / "twin.log", backlash and {"TEM_TWIN_TILT_BACKLASH": backlash}):
                arg = dict(path=str(path), task=self.task["name"], seeds=cases, port=self.port, limit=self.task["time_limit_s"],
                           names=self.task["trace_metrics"], out=str(part))
                p = subprocess.run([sys.executable, "-m", "factory.evaluate", json.dumps(arg)], cwd=ROOT, capture_output=True, text=True, encoding="utf-8", errors="replace",
                                   timeout=len(cases) * (self.task["time_limit_s"] + 60) + 120)
            self.ledger["twin_seconds"] += time.time() - t
            if p.returncode:
                raise RuntimeError("evaluation harness failed: " + p.stderr[-1500:])
            parts.append(json.loads(part.read_text(encoding="utf-8")))
        res = parts[0]
        if len(parts) > 1:
            runs = [r for x in parts for r in x["runs"]]
            rate, sec = sum(r["ok"] for r in runs) / len(runs), sum(r["seconds"] for r in runs) / len(runs)
            res = {"rate": rate, "mean_seconds": sec, "score": rate / (1 + sec / 300), "runs": runs,
                   "load_error": next((x["load_error"] for x in parts if x["load_error"]), None)}
            out.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
        self.say("  %s on %s: pass %.2f, %.1f s, score %.3f" % (path.parent.name, label, res["rate"], res["mean_seconds"], res["score"]))
        return res

    def learn(self, best):
        """Ask for new lessons. They are saved in the run folder; a person reads them before they go into knowledge/."""
        history = "%s\n\nBest version (%s):\n```python\n%s\n```\n%s" % (
            json.dumps(self.ledger["versions"], default=str), best[1].parent.name, best[2], best[3][:6000])
        n = len(self.ledger["llm_calls"]) + 1
        self.ask(knowledge.question(self.task["name"], history))
        reply = (self.dir / ("call%02d_reply.md" % n)).read_text(encoding="utf-8")
        for name, text in knowledge.proposals(reply).items():
            (self.dir / ("proposed_lessons_%s.md" % name)).write_text(text, encoding="utf-8")
        self.say("  proposed lessons saved in %s" % self.dir)

    def build(self, start=None):
        t, best, feedback, stale, notes = self.task, None, None, 0, ""
        base = "# Task\n%s\n\n%s\n# Score\nsuccess rate / (1 + mean run time / 300 s), on seeds you have not seen.\n" % (
            yaml.safe_dump({k: t[k] for k in ("name", "goal", "success", "parameters", "time_limit_s", "starting_settings") if k in t}, sort_keys=False, width=110),
            (self.prompts / "api.md").read_text(encoding="utf-8")) + self.lessons
        if "notes" in t:                                           # what people know about this task
            base += "\n# Notes on this task\n" + t["notes"]
        while len(self.ledger["llm_calls"]) < self.calls:
            if self.ledger["twin_seconds"] > 60 * self.set["max_twin_minutes"]:
                self.say("  twin time used up, stopping")
                break
            if start:
                code = start
            else:
                tries, budget = self.budget()
                kind, code = self.ask(base + notes + (feedback or "\nWrite the first version.") + budget)
                if kind == "experiment" and tries > 0:
                    notes += self.experiment(code)
                    continue
            v, start = "v%02d" % len(self.ledger["llm_calls"]), None   # v00: a given skill, tested before the LLM sees it
            path = self.dir / v / (t["name"] + ".py")
            path.parent.mkdir()
            path.write_text(code, encoding="utf-8")
            rec = {"version": v, "problems": checker.check(code)}
            self.ledger["versions"].append(rec)
            if rec["problems"]:
                self.say("  %s rejected by the rule checker: %s" % (v, rec["problems"][:4]))
                report, rank = "Not run, the rule checker refused it:\n" + "\n".join(rec["problems"]), (-1.0, 0.0)
            else:
                train = self.test(path, span(t["seeds"]["train"]), "train")
                rec["train"], report, rank = train["score"], "## Train seeds\n" + evidence(train), (0.0, train["score"], closeness(train, t.get("error")))
                if train["rate"] == 1:
                    val = self.test(path, span(t["seeds"]["validation"]), "validation")
                    rec["validation"], rank = val["score"], (1.0, val["score"], closeness(val, t.get("error")))
                    report = "## Validation seeds (new to the skill)\n" + evidence(val)
                    rec["validation_rate"] = val["rate"]
                    if val["rate"] == 1 and "stress" in t:
                        st = self.test(path, stress_cases(t["stress"]), "stress")
                        rec["stress"], rec["stress_rate"], rank = st["score"], st["rate"], (2.0, st["score"])
                        report = ("All official seeds pass (score %.3f). ## Stress cases: starts harder than the official seeds "
                                  "(each case names what was changed)\n" % val["score"]) + evidence(st, failures=4)
            self.save()
            if best is None or rank > best[0]:
                best, stale = (rank, path, code, report), 0
            else:
                stale += 1
            if rec.get("stress_rate" if "stress" in t else "validation_rate") == 1:
                self.say("  %s passes everything" % v)
                break
            if stale >= self.set["patience"]:
                self.say("  no improvement in %d versions, stopping" % stale)
                break
            feedback = "\n# Your latest version (%s)\n```python\n%s\n```\n\n# Evidence\n%s\n" % (v, code, report)
            if best[1] != path:
                feedback += "\n# Best version so far (%s), better than the latest\n```python\n%s\n```\n%s\n" % (
                    best[1].parent.name, best[2], best[3][:3000])
            feedback += "\nFind the cause of the failures in the evidence, then write the repaired complete file."
        if best is None:
            self.save()
            return self.say("no version was tested")
        self.ledger["chosen"] = best[1].parent.name
        if self.set["learn"]:                                      # before the exam, so nothing of the exam can enter a lesson
            self.learn(best)
        if best[0][0] >= 1 and self.exam:                          # an exam of a skill that fails its train seeds tells nothing
            exam = self.test(best[1], span(t["seeds"]["exam"]), "exam")
            self.ledger["exam"] = {k: exam[k] for k in ("rate", "mean_seconds", "score")}
            if "stress_exam" in t:
                se = self.test(best[1], stress_cases(t["stress_exam"]), "stress_exam")
                self.ledger["stress_exam"] = {k: se[k] for k in ("rate", "mean_seconds", "score")}
        self.save()
        calls = self.ledger["llm_calls"]
        self.say("chosen %s | LLM calls %d, tokens out %d | twin time %.0f s | exam %s\n%s" % (
            self.ledger["chosen"], len(calls), sum(c["output_tokens"] for c in calls), self.ledger["twin_seconds"],
            self.ledger.get("exam"), best[1]))


if __name__ == "__main__":
    from .modes import run_mode, split_mode
    mode, cmdline = split_mode(sys.argv[1:])
    if mode != "single":
        sys.exit(run_mode(mode, cmdline))
    ap = argparse.ArgumentParser(description="Let an LLM build one skill on the twin.")
    ap.add_argument("task")
    for name, value in DEFAULTS.items():                             # every setting of config.py is also an option here
        if isinstance(value, bool):
            ap.add_argument("--" + name, action=argparse.BooleanOptionalAction, default=None, help="default: %s" % value)
        else:
            ap.add_argument("--" + name.replace("_", "-"), type=type(value) if value is not None else str, help="default: %s" % value)
    ap.add_argument("--prompts", default=PROMPTS, help="folder with system.md and api.md")
    ap.add_argument("--start", help="skill file to improve instead of starting from nothing")
    ap.add_argument("--mode", default="single", help="single (this loop) or another loop in factory/modes/")
    a = ap.parse_args(cmdline)
    f = Factory(a.task, {k: getattr(a, k) for k in DEFAULTS}, a.prompts)
    f.build(Path(a.start).read_text(encoding="utf-8") if a.start else None)
