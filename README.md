# AI Skill Factory for Autonomous Microscopy (Team ANL)

Microscopy Hackathon 3, [challenge 3.13](https://github.com/christophys/MLM3_Challenges/tree/main/skill_factory).

The **factory** lets an LLM write a microscope skill, tests it on a digital twin of a TEM, sends the evidence back and lets
the LLM repair it, until the skill works on conditions it has not seen. The finished **skills** are plain Python files that
run without an LLM.

**New here? Read [HOW_IT_WORKS.md](HOW_IT_WORKS.md)**: the idea, the words and the results in plain language.

```
task file -> LLM writes a skill -> rule checker -> digital twin -> passes: final exam -> skills/
                    ^                                   |
                    +---------- evidence, if it fails --+
```

## Start

```sh
git clone https://github.com/ksuman1612/MLM3-Challenge-TEMSkill-ANL && cd MLM3-Challenge-TEMSkill-ANL
./setup.sh                                                # needs pixi (https://pixi.sh); Windows: powershell -ExecutionPolicy Bypass -File setup.ps1
pixi run python -m factory.selftest                       # checks the setup, no LLM call
pixi run python -m factory.loop center_c2_aperture --calls 5   # builds a skill, needs the Claude Code CLI, logged in
```

## Status

Official scorer with the rules of 17 December 2026 ([all runs](results/official_17dec/README.md)):

| Skill | Passed | Mean time | Score | Notes |
|---|---|---|---|---|
| `tem_autofocus` | 10/10 | 8.0 s | 0.974 | [details](results/tem_autofocus/README.md) |
| `eucentric_height` | 10/10 | 8.2 s | 0.973 | two lines edited by hand, [details](results/eucentric_height/README.md) |
| `center_c2_aperture` | 5/5 | 3.2 s | 0.989 | two numbers changed by hand after the rule change, [details](results/center_c2_aperture/README.md) |
| `find_particles` | 10/10 | 11.2 s | 0.964 | thin margin: lowest F1 0.61, limit 0.60, [details](results/find_particles/README.md) |
| `raster_count` | 10/10 | 11.8 s | 0.962 | [details](results/raster_count/README.md) |
| **Total** | 45/45 | | **0.973** | 26 LLM calls, $11.83 list price, 234 min of twin time |

**New, sixth task:** `objective_astigmatism` by Sukriti, not scored by the organizers. Task, start, check and a hand-made reference are in
place ([results](results/objective_astigmatism/README.md)); no factory run yet.

With Suman's C2 skill in place of ours, the whole set passed 50/50 in complete runs, total 0.974. **Which skill of each task we hand in is
still open.** See the [checklist](CHECKLIST.md), the [scoreboard of every test](results/scoreboard/README.md), [pictures of every
skill](results/gallery/README.md) and the [project notes](NOTES.md).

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
