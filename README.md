# AI Skill Factory for Autonomous Microscopy (Team ANL)

Microscopy Hackathon 3, [challenge 3.13](https://github.com/christophys/MLM3_Challenges/tree/main/skill_factory).

The **factory** lets an LLM write a microscope skill, tests it on a digital twin of a TEM, sends the evidence back and lets
the LLM repair it, until the skill works on conditions it has not seen. The finished **skills** are plain Python files that
run without an LLM.

**Watch the video:** https://youtu.be/718S7Pflam0

[![Watch the project video on YouTube](https://img.youtube.com/vi/718S7Pflam0/hqdefault.jpg)](https://youtu.be/718S7Pflam0)

**New here? Read [HOW_IT_WORKS.md](HOW_IT_WORKS.md)**: the idea, the words and the results in plain language.

```
task file -> LLM writes a skill -> rule checker -> digital twin -> passes: final exam -> skills/
                    ^                                   |
                    +---------- evidence, if it fails --+
```

## Start

```sh
git clone https://github.com/ksuman1612/MLM3-AI-Skill-for-Autonomous-Microscopy-ANL && cd MLM3-AI-Skill-for-Autonomous-Microscopy-ANL
./setup.sh                                                # needs pixi (https://pixi.sh); Windows: powershell -ExecutionPolicy Bypass -File setup.ps1
pixi run python -m factory.selftest                       # checks the setup, no LLM call
pixi run python -m factory.loop center_c2_aperture --calls 5   # builds a skill, needs the Claude Code CLI, logged in
```

## Status

Six people built **three factories** independently and merged them on 17 December. The frame of this repository is `factory/`: one
command, one strict rule checker, one set of task files, one seed split. The other two loops come in as modes and as separate folders,
because a measured comparison showed that none of them wins every task.

### One factory: build all five and pick the best

![The whole workflow: a job goes to the loop with the best record on it, the primary, secondary and backup loops, then one contest for every skill](docs/workflow/factory_workflow.png)

In the picture, the primary loop is Suman's, the secondary loop Yuqing's and the backup loop Joseph's.

```
pixi run python -m factory all --llm cli          # Suman's loop on all five tasks, on the Claude Code subscription
pixi run python -m factory.build_all --install    # each task on its best loop, the others as fallback, best skill chosen
```

1. **Build.** Each task goes straight to the loop with the best record on it: `find_particles` to Yuqing's, the other four, and any new
   task, to Suman's (`FIRST` in `factory/build_all.py`). Suman's loop (`factory/modes/stateless/`) works like this: write, strict rule check, train seeds, stress cases,
   held-out seeds, repair, then a speed phase once a version passes. Yuqing's
   (`factories/yuqing/`) lets Claude experiment in one long session first. If the first loop delivers nothing that passes, the other one runs. If both deliver nothing, Joseph's
   single-reply loop (`factory/loop.py`) is the backup. `--escalate always` runs all three.
2. **Gate.** Every candidate goes through `factory/checker.py`; a file that breaks a rule is out.
3. **Choose.** The organizers' scorer runs each candidate on a fresh twin on selection seeds 900-909, which no loop trains or
   validates on. Ranking: success rate, then score, then time; on a tie the current skill stays.
4. **Deliver.** `--install` copies the winners to `skills/` and writes `selection.md` with every candidate and why it won or lost.

Shared by all loops: the strict checker, a fresh twin per run, the seed guard in `factory/config.py`, the organizers' scorer.
Details in [factory/BUILD_ALL.md](factory/BUILD_ALL.md). The choose step, run on the candidates we have
(`--no-build`, [results/build_all/no_build_check](results/build_all/no_build_check)), picks the hand-in set below for all five tasks.
**First live build, 17 December** ([results/live_build_17dec](results/live_build_17dec/README.md)): Suman's loop, on real Claude calls, delivered four of the five skills.
Autofocus passed the ordinary starts but not all of our stress cases, so it delivered nothing. Three harness bugs turned up and were
fixed on the way; eucentric height needed a second run because of one of them. Yuqing's loop, started from `build_all` on the aperture task, then
delivered a skill in one session that passed the gate and scored 10/10 (0.975) on seeds 900-909.

**Jury benchmark** ([results/jury_benchmark](results/jury_benchmark/README.md)): the hand-in set on ten seeds nothing had used before, and on harder starts.

| Part | From |
|---|---|
| Loop, speed phase, lessons, run tracing | Suman |
| Strict rule checker, fresh twin, task files, Windows support, single-reply loop | Joseph |
| Seed guard, stress cases, eucentric reference | Justin |
| Factory time kept out of the skill's time | Tugba |
| Custom start/check registry, astigmatism task | Sukriti |
| Agentic fallback, find particles and raster count skills | Yuqing |

### The three loops, measured

Each factory built the same task from scratch, and the skill it produced was scored with the organizers' own scorer on seeds 900-909,
which no factory had seen. One run per factory per task ([the whole comparison](docs/factory_comparison/index.html),
[raw files](results/factory_comparison/raw)):

| Task | Suman's loop | Joseph's loop | Yuqing's loop |
|---|---|---|---|
| `center_c2_aperture` (easy) | **0.995**, 2 calls | 0.993, 1 call | 0.963, 3 sessions |
| `eucentric_height` (medium) | **0.993**, 2 calls | 0.750 (8/10), 5 calls | 0.980, 3 sessions |
| `find_particles` (hard) | no working skill | 12/15 validation, 17/20 own exam | 3/5 held out, stopped at the time box |

The cheap stateless loop is the best where a task yields in a couple of calls, and it stalls completely where it does not. The agentic
loop never collapsed on a task and costs 3 to 20 times more. The single-reply loop sits between them. Nobody's loop solved
`find_particles` from scratch today.

### Skills we hand in

Picked per task from the same neutral test, not per factory. The organizers' scorer, run once on exactly these five files
([results/official_17dec/final](results/official_17dec/final)):

| Skill | Made by | Starts 100-104 | Starts 110-114 | Notes |
|---|---|---|---|---|
| `tem_autofocus` | Suman's factory | 5/5, 0.7 s, 0.998 | 5/5, 0.7 s, 0.998 | one attribute walk rewritten to pass the checker, [details](results/tem_autofocus/README.md) |
| `eucentric_height` | merged factory, Suman's loop, live | 5/5, 1.7 s, 0.994 | 5/5, 0.994 | replaced on 17 December, 22:10, [details](results/eucentric_height/README.md) |
| `center_c2_aperture` | Suman's factory | 5/5, 1.3 s, 0.996 | 5/5, 1.5 s, 0.995 | [details](results/center_c2_aperture/README.md) |
| `find_particles` | Yuqing's factory | 5/5, 27.0 s, 0.917 | 5/5, 20.0 s, 0.938 | made to stand alone, [details](results/find_particles/README.md) |
| `raster_count` | Yuqing's factory | 5/5, 7.2 s, 0.977 | 5/5, 6.6 s, 0.979 | [details](results/raster_count/README.md) |
| **Total** | | **25/25, 0.976** | **25/25, 0.981** | previous set: 0.973, tag `handin-fallback` |

The totals were measured before `eucentric_height` was replaced. The exact set we hand in was run once more on starts 100-104:
**25/25, 0.979** ([file](results/official_17dec/final/official_100-104_new_eucentric.json)).

**New, sixth task:** `objective_astigmatism` by Sukriti, not scored by the organizers. Task, start, check and a hand-made reference are in
place ([results](results/objective_astigmatism/README.md)); no factory run yet.

See the [checklist](CHECKLIST.md), the [one-page write-up](docs/WRITEUP.md), the [scoreboard of every test](results/scoreboard/README.md),
[pictures of every skill](results/gallery/README.md) and the [project notes](NOTES.md).

## Autofocus results

| Skill | Normal starts | Mean time | Score | Other specimens, never shown to the LLM |
|---|---|---|---|---|
| organizers' example | 4/5 | 18.5 s | 0.75 | not tested |
| factory, first draft (1 LLM call) | 40/40 | 10.9 s | 0.965 | not tested |
| **factory, repaired (`skills/`)** | 40/40 | 13.6 s | 0.957 | **11/12** |
| hand-made v4 (`reference/`) | 10/10 | 3.9 s | 0.987 | 8/12 (separate, slightly easier test) |

Timed on one Mac, on different seeds, so compare times with care (the example took 18 to 29 s in
different sessions). On starts over a hole, MgO cubes and SrTiO3, the first
draft passed 2/9 and the repaired skill 6/9; SrTiO3 is still 0/3. Over all 13 other specimens we tried, the repaired skill passes
29/39 and v4 27/39. On gold it also passes 9/9 from 410 kx to 1050 kx, where atoms appear. It fails on SrTiO3, Si3N4 and steel
([details](results/tem_autofocus/README.md)). Both runs together: 6 LLM calls, about 85 minutes of twin
time. All prompts, replies and measurements are in [results/tem_autofocus](results/tem_autofocus).

## Model and development log

- **LLM:** Claude Opus 5.5 (`claude-opus-5-5`), called through the Claude Code CLI (`claude -p`) with no tools and no access to our
  files. The call is one function in [factory/llm.py](factory/llm.py), so another model can replace it.
- **Iterations, LLM calls, tokens and twin time per task:** [results/SUMMARY.md](results/SUMMARY.md)
- **Which attempts failed and why:** [autofocus](results/tem_autofocus/README.md), [C2 aperture](results/center_c2_aperture/README.md)
- **Comparing prompt versions:** `pixi run python -m factory.prompt_eval`

## Folders

| Folder | Content |
|---|---|
| `tasks/` | one YAML file per task: goal, pass rule, seeds |
| `factory/` | loop, rule checker, twin runner, and the instructions for the LLM in `factory/prompts/` |
| `skills/` | finished skills, one file per task |
| `results/` | evidence of every run we report |
| `reference/` | hand-made skills, for comparison only |
| `evaluation/` | scripts to look at the twin and the seeds |

How to build the next skill: [CLAUDE.md](CLAUDE.md).
