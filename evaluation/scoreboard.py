"""Every test of every skill in one place, rebuilt from the files in results/.

    pixi run python evaluation/scoreboard.py      # writes results/scoreboard/: README.md, all_tests.csv, scoreboard.png"""
import csv
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

R = Path(__file__).resolve().parents[1] / "results"
OUT = R / "scoreboard"
OUT.mkdir(exist_ok=True)
NAMES = {"tem_autofocus": "Autofocus", "eucentric_height": "Eucentric height", "center_c2_aperture": "C2 aperture",
         "find_particles": "Find particles", "raster_count": "Raster count"}
OLD, NEW, OWN = "official rules until 16 Dec", "official rules of 17 Dec", "stage error taken out of the score"
P1, P2 = "find_particles/20261215-213353-find_particles", "find_particles/20261215-231920-find_particles"
H, C = "eucentric_height/20261215-210258-eucentric_height", "raster_count/20261215-221000-raster_count"
# (label, kind, rules, file), in the order the tests were made, per skill
TESTS = {
    "tem_autofocus": [
        ("organizers' example", "other", OLD, "tem_autofocus/comparison/organizers_example_seeds1-5.json"),
        ("hand-made v4", "other", OLD, "tem_autofocus/comparison/handmade_v4_official_seeds401-410.json"),
        ("run 1 v01, exam", "exam", OLD, "tem_autofocus/run1_from_nothing/v01_exam.json"),
        ("run 2 v00, hard cases", "development", OLD, "tem_autofocus/run2_repair/v00_stress.json"),
        ("run 2 v02, hard cases", "development", OLD, "tem_autofocus/run2_repair/v02_stress.json"),
        ("run 2 v02, exam", "exam", OLD, "tem_autofocus/run2_repair/v02_exam.json"),
        ("run 2 v02, new hard cases", "exam", OLD, "tem_autofocus/run2_repair/v02_stress_exam.json"),
        ("run 2 v02, other specimens", "other", OLD, "tem_autofocus/generalisation/other_specimens.json")],
    "eucentric_height": [
        ("v03, training", "development", OLD, H + "/v03/v03_train.json"),
        ("v03, validation", "development", OLD, H + "/v03/v03_validation.json"),
        ("v03, exam", "exam", OLD, H + "/v03/v03_exam.json")],
    "center_c2_aperture": [
        ("run 1 v02, training", "development", OLD, "center_c2_aperture/run1_from_nothing/v02_train.json"),
        ("run 1 v04, training", "development", OLD, "center_c2_aperture/run1_from_nothing/v04_train.json"),
        ("run 1 v02, exam", "exam", OLD, "center_c2_aperture/run1_from_nothing/v02_exam.json"),
        ("run 2 v00, training", "development", OLD, "center_c2_aperture/run2_repair/v00_train.json"),
        ("run 2 v01, training", "development", OLD, "center_c2_aperture/run2_repair/v01_train.json"),
        ("run 2 v01, validation", "development", OLD, "center_c2_aperture/run2_repair/v01_validation.json"),
        ("run 2 v01, exam", "exam", OLD, "center_c2_aperture/run2_repair/v01_exam.json")],
    "find_particles": [
        ("run 1 v04, training", "development", OLD, P1 + "/v04/v04_train.json"),
        ("run 1 v05, training", "development", OLD, P1 + "/v05/v05_train.json"),
        ("run 1 v06, training", "development", OLD, P1 + "/v06/v06_train.json"),
        ("run 2 v01, training", "development", OWN, P2 + "/v01/v01_train.json"),
        ("run 2 v02, training", "development", OWN, P2 + "/v02/v02_train.json"),
        ("run 2 v02, validation", "development", OWN, P2 + "/v02/v02_validation.json"),
        ("run 2 v03, training", "development", OWN, P2 + "/v03/v03_train.json"),
        ("run 2 v03, validation", "development", OWN, P2 + "/v03/v03_validation.json"),
        ("run 2 v03, exam", "exam", OWN, P2 + "/v03/v03_exam.json"),
        ("hand-made v2, alone", "other", OLD, "find_particles/landmark_v2_official_check_12_starts.txt"),
        ("hand-made v3, alone", "other", OLD, "find_particles/landmark_v3_official_check_12_starts.txt"),
        ("hand-made v5, alone", "other", OLD, "find_particles/landmark_v5_official_check_14_starts.txt"),
        ("hand-made v6, in order", "other", OLD, "find_particles/official_order_v6_diagnosis.txt"),
        ("hand-made v7, in order", "other", OLD, "find_particles/official_order_v7_diagnosis.txt"),
        ("hand-made v8, in order", "other", OLD, "find_particles/official_order_v8_diagnosis.txt")],
    "raster_count": [
        ("v03, training", "development", OLD, C + "/v03/v03_train.json"),
        ("v03, validation", "development", OLD, C + "/v03/v03_validation.json"),
        ("v03, exam", "exam", OLD, C + "/v03/v03_exam.json")]}
# (label, rules, file, what was in the set)
OFFICIAL = [
    ("16 Dec\n100-104", OLD, "official_100-104.json", "four skills, no find particles"),
    ("16 Dec\n110-114", OLD, "official_110-114.json", "four skills, no find particles"),
    ("16 Dec\nwith v5", OLD, "official_five_skills_100-104.json", "hand-made find particles v5"),
    ("17 Dec\nfirst run", NEW, "official_17dec/before_c2_fix_100-104.txt", "factory find particles, our old C2"),
    ("17 Dec\n100-104", NEW, "official_17dec/starts_100-104.json", "factory find particles, Suman's C2"),
    ("17 Dec\n110-114", NEW, "official_17dec/starts_110-114.json", "factory find particles, Suman's C2")]


def measured(task, d):
    """The number the official check looks at, with its limit."""
    if not isinstance(d, dict):
        return "", ""
    if task == "tem_autofocus":
        return d.get("defocus_nm", ""), "below 50 nm"
    if task == "eucentric_height":
        return d.get("end_um", ""), "below 0.5 um"
    if task == "center_c2_aperture":
        return d.get("end", ""), "below 0.01"
    if task == "find_particles":
        return d.get("f1", ""), "F1 at least 0.6"
    return d.get("relative_error", ""), "at most 0.15"


def read(path, task=None):
    """[(task, start, passed, seconds, details)] from any of our result files."""
    f = R / path
    if f.suffix == ".json":
        d = json.loads(f.read_text(encoding="utf-8"))
        if "tasks" in d:
            return [(t, r["seed"], bool(r["ok"]), r["seconds"], r) for t, v in d["tasks"].items() for r in v.get("runs", []) if task in (None, t)]
        return [(task, r["seed"], bool(r["ok"]), r["seconds"], r.get("check")) for r in d["runs"]]
    rows = []
    for line in f.read_text(encoding="utf-8").splitlines():
        a = re.match(r"(\w+)\s+seed (\d+)\s+(ok|FAIL)\s+([\d.]+) s\s+(\{.*\})", line)                 # the organizers' scorer
        b = re.match(r"start (\d+)\s+([\d.]+) s.*?(\{.*?\})", line)                                   # our test of the hand-made versions
        if a:
            rows.append((a[1], int(a[2]), a[3] == "ok", float(a[4]), json.loads(a[5])))
        elif b:
            f1 = float(re.search(r"'f1': ([\d.]+)", b[3])[1])
            rows.append((task, int(b[1]), f1 >= 0.6, float(b[2]), {"f1": f1}))
    return rows


every, table = [], {t: [] for t in NAMES}


def add(task, label, kind, rules, path, rows):
    n, ok, sec = len(rows), sum(r[2] for r in rows), sum(r[3] for r in rows) / max(len(rows), 1)
    table[task].append((label, kind, rules, n, ok, sec, ok / n / (1 + sec / 300) if n else 0, path))
    for _, start, passed, s, d in rows:
        value, limit = measured(task, d)
        every.append([NAMES[task], label.replace("\n", " "), kind, rules, start, "pass" if passed else "FAIL", round(s, 1),
                      "%.4g" % value if value != "" else "", limit, path])


for task, tests in TESTS.items():
    for label, kind, rules, path in tests:
        rows = read(path, task)
        assert rows, path
        add(task, label, kind, rules, path, rows)
totals = []
for label, rules, path, what in OFFICIAL:
    rows, part = read(path), {}
    for task in NAMES:
        mine = [r for r in rows if r[0] == task]
        if mine:
            add(task, "official, " + label.replace("\n", ", "), "official", rules, path, mine)
            part[task] = table[task][-1][6]
    totals.append((label, rules, what, part, sum(part.values()) / 5, sum(r[2] for r in rows), len(rows)))
rows = read("official_17dec/our_corrected_c2_100-104.txt")
add("center_c2_aperture", "official, 17 Dec, ours corrected", "official", NEW, "official_17dec/our_corrected_c2_100-104.txt", rows)

with open(OUT / "all_tests.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["skill", "test", "kind", "rules", "start", "result", "seconds", "measured", "limit", "file"])
    w.writerows(every)

# the figure
for font in (Path.home() / "Library/Fonts").glob("cmunss.*"):
    font_manager.fontManager.addfont(str(font))
HAVE = [f.name for f in font_manager.fontManager.ttflist]
plt.rcParams.update({"font.size": 12, "font.family": ["CMU Sans Serif"] * ("CMU Sans Serif" in HAVE) + ["DejaVu Sans"]})
KIND = {"development": ("#56B4E9", "development (training, validation)"), "exam": ("#0072B2", "exam, starts never shown to Claude"),
        "official": ("#009E73", "organizers' scorer"), "other": ("#BBBBBB", "comparison or hand-made")}
SK = dict(zip(NAMES, ("#0072B2", "#56B4E9", "#009E73", "#E69F00", "#CC79A7")))
fig = plt.figure(figsize=(21, 17), constrained_layout=True)
top, bottom = fig.subfigures(2, 1, height_ratios=(0.75, 1.5))
ax = top.subplots()
for i, (label, rules, what, part, total, ok, n) in enumerate(totals):
    y = 0
    for t in NAMES:
        ax.bar(i, part.get(t, 0) / 5, 0.62, bottom=y, color=SK[t], edgecolor="white", label=NAMES[t] if i == 0 else None)
        y += part.get(t, 0) / 5
    ax.text(i, y + 0.015, "%.3f  (%d of %d passed)" % (total, ok, n), ha="center", fontsize=14)
ax.axvline(2.5, color="0.4", ls="--", lw=1)
ax.text(2.45, 1.06, "old rules", ha="right")
ax.text(2.55, 1.06, "new rules", ha="left")
ax.set_xticks(range(len(totals)), ["%s\n%s" % (t[0], t[2]) for t in totals])
ax.set_ylim(0, 1.13)
ax.set_ylabel("challenge score (1 is the maximum)")
ax.set_title("Official total score, and what each skill adds to it (at most 0.2 each)", fontsize=16)
ax.legend(loc="center left", bbox_to_anchor=(1.0, 0.5))
axes = bottom.subplots(1, 5)
bottom.suptitle("Every test of every skill, oldest at the top: share of starts passed", fontsize=16)
most = max(len(v) for v in table.values())
for x, (t, v) in zip(axes, table.items()):
    for j, (label, kind, rules, n, ok, *_) in enumerate(v):
        x.barh(j + 0.2, 100 * ok / n, 0.36, color=KIND[kind][0])
        x.barh(j + 0.2, 100, 0.36, facecolor="none", edgecolor="0.6", lw=0.7)
        x.text(0, j - 0.04, label, va="bottom", ha="left")
        x.text(100, j - 0.04, "%d/%d" % (ok, n), va="bottom", ha="right")
    x.set(ylim=(most - 0.4, -0.6), xlim=(-1, 101), yticks=[], xlabel="starts passed (%)")
    x.set_title(NAMES[t])
bottom.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c, label=n) for c, n in KIND.values()], loc="outside lower center", ncols=4)
fig.savefig(OUT / "scoreboard.png", dpi=100)

# the page
tests = len(every)
L = ["# Scoreboard: every test of every skill", "", "Made by `evaluation/scoreboard.py` from the files in `results/`. %d single tests, %d passed; each one is a row in "
     "`all_tests.csv` with its start, time, measured value and file." % (tests, sum(r[5] == "pass" for r in every)), "", "![](scoreboard.png)", "",
     "Score of a skill = share of starts passed / (1 + mean time / 300 s). Total = mean of the five; a missing skill counts as 0.", "",
     "## Official totals", "", "| Run | Rules | What was in it | Passed | Total |", "|---|---|---|---|---|"]
L += ["| %s | %s | %s | %d/%d | **%.3f** |" % (a.replace("\n", ", "), r, w, ok, n, tot) for a, r, w, _, tot, ok, n in totals]
# score and cost side by side: our own five skills, on the official runs with the final rules
FINAL = {t: ["official, 17 Dec, ours corrected"] if t == "center_c2_aperture" else ["official, 17 Dec, 100-104", "official, 17 Dec, 110-114"] for t in NAMES}
L += ["", "## Score and cost of our five skills", "", "| Skill | Passed | Mean time | Score | Factory runs | LLM calls | Output tokens | List price | Twin time |", "|---|---|---|---|---|---|---|---|---|"]
whole = [0, 0, 0.0, 0, 0, 0, 0.0, 0.0]
for t in NAMES:
    mine = [v for v in table[t] if v[0] in FINAL[t]]
    n, ok = sum(v[3] for v in mine), sum(v[4] for v in mine)
    sec = sum(v[3] * v[5] for v in mine) / n
    sc = ok / n / (1 + sec / 300)
    led = [json.loads(f.read_text(encoding="utf-8")) for f in sorted(R.glob(t + "/*/ledger.json"))]
    calls = [c for d in led for c in d["llm_calls"]]
    cost = [len(led), len(calls), sum(c["output_tokens"] for c in calls), sum(c["list_price_usd"] or 0 for c in calls), sum(d["twin_seconds"] for d in led) / 60]
    whole = [a + b for a, b in zip(whole, [ok, n, sc / 5, *cost])]
    L.append("| %s | %d/%d | %.1f s | %.3f | %d | %d | %s | $%.2f | %.0f min |" % (NAMES[t], ok, n, sec, sc, *cost[:2], format(cost[2], ","), *cost[3:]))
L += [
      "| **Total** | **%d/%d** | | **%.3f** | %d | %d | %s | $%.2f | %.0f min |" % (whole[0], whole[1], whole[2], whole[3], whole[4], format(whole[5], ","), whole[6], whole[7]),
      "", "C2 aperture is our own corrected skill, scored in a separate run on starts 100 to 104. The runs of the whole set used Suman's C2 skill."]
for t, v in table.items():
    L += ["", "## " + NAMES[t], "", "| Test | Kind | Rules | Passed | Mean time | Score |", "|---|---|---|---|---|---|"]
    L += ["| %s | %s | %s | %d/%d | %.1f s | %.3f |" % (a, k, r, ok, n, s, sc) for a, k, r, n, ok, s, sc, _ in v]
L += ["", "## Read this before comparing numbers", "",
      "- **Old and new rules are not the same test.** On 17 December the organizers made the stage exact for the two particle tasks, gave every start a clean "
      "column and changed the C2 task.", "- find particles run 2 was made with the stage error taken out of the score. That was not official then; it is close to the official rules now.",
      "- Not here, because only their totals were saved: training and validation of the autofocus runs (all passed, see `tem_autofocus/`), and the versions "
      "that did not run or broke a rule. Experiments of the LLM are not tests. Hand-made v8 crashed during its fourth start; the other skills also ran in "
      "the v5 to v8 order tests, see the logs in `find_particles/`.",
      "- Times were measured on a busy Mac, so compare them with care.", "- The gallery run (`../gallery/`, 24/25, find particles start 103 failed with F1 0.597) is for pictures and is not counted here."]
(OUT / "README.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("\n".join(L[:20]))
