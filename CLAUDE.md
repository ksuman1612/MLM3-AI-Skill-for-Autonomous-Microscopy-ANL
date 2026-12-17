# Guide for people and coding agents

Goal: five microscope skills made by one factory. Deadline: 17 December 2026, 23:59 EST. A missing skill scores 0.

## Words
- **Factory**: `factory/`, the tool. An LLM writes, tests and repairs skills with it.
- **Mode**: another loop inside the same command, `python -m factory.loop <task> --mode <name>`. `single` (the
  default) is `factory/loop.py`; `stateless` is Suman Kumari's loop, see `factory/modes/stateless/README.md`.
- **Instructions**: `factory/prompts/`, what the LLM is told. `system.md` has the rules, `api.md` the microscope commands.
- **Settings**: `factory/config.py`, all of them, with their defaults. `settings:` in a task file or an option on the command line overrides them.
- **Knowledge base**: `knowledge/`, lessons from earlier runs, given to the LLM with every task.
- **Skill**: one Python file with `SKILL = {...}` and `run(microscope, **params) -> dict`. It never calls an LLM. This is not a
  Claude Code skill (`SKILL.md`).

## Setup
1. Install [pixi](https://pixi.sh) and the [Claude Code CLI](https://claude.com/claude-code), and log in to the CLI.
2. macOS or Linux: `./setup.sh`. Windows (PowerShell): `powershell -ExecutionPolicy Bypass -File setup.ps1`. Both download the
   organizers' repositories into `external/` (never commit or edit them) and the environment. Run it again after each update of
   the pinned versions.
3. `pixi run python -m factory.selftest` must print a pass rate of 1.00 for `tem_autofocus`.

`pixi.lock` covers Apple Silicon and Intel Macs, Linux and Windows. Run so far only on an Apple Silicon Mac; on the other
systems step 3 is the test. Without pixi: Python 3.12 with the packages of `pixi.toml`, and the two repositories in `external/`;
the factory finds them by itself. Keep it that way: no `signal.alarm`, no fixed paths, and `encoding="utf-8"` for every file.

## Build a skill
1. Put your name next to the task in `README.md`, so two people do not build the same one.
2. Read `tasks/<task>.yaml` and the official `prepare` and `check` in `external/MLM3_Challenges/mlm3/skills.py`.
3. Look at the start states: `pixi run twin-gui`, then in another terminal `pixi run python evaluation/show.py <task> <seed>`.
4. Add to `factory/prompts/api.md` any AutoScript command the task needs. Try it on the twin first.
5. `pixi run python -m factory.loop <task> --calls 5`. Each call counts against your Claude usage, so agree on the number first.
   To improve an existing skill: add `--start path/to/skill.py`. Up to 2 of the calls may be experiments (`--experiments N`): the LLM
   measures something on two train starts before it writes the skill.
6. Read `runs/factory/<run>/callNN_reply.md` (the diagnosis) and `ledger.json` (scores, LLM calls, twin time).
7. If the LLM is stuck, improve the instructions or the evidence, not the skill by hand. A hand-made skill goes to `reference/`.
   Lessons go to `knowledge/` (read its README), never the answer for one sample. Every run keeps a copy of its prompts and their ID.
   `pixi run python -m factory.prompt_eval` compares prompt versions over the logged runs; with a task and `--prompts A B` it makes new
   runs, which cost LLM calls.
8. Copy the chosen skill to `skills/<task>.py`, and the prompts, replies, `ledger.json` and exam files to `results/<task>/`.
9. Run the organizers' check on a fresh twin: `pixi run twin`, then in another terminal
   `pixi run bench skills --seeds 5 --first-seed 100 --tasks <task>`. Do this once, at the end, and save `skills/result.json` in
   `results/<task>/`. If it fails, use other seeds to find the cause.
10. `pixi run python -m factory.report > results/SUMMARY.md`, and write `results/<task>/README.md`: which attempts failed and why.

## What the organizers want (their answer and README, 15 December 2026)
- **Skills**: one Python file per task. No LLM, network or `twin.*` call inside.
- **Factory**: the loop code, all prompts, and the model (name, version, how it is called). Others should be able to re-run it.
- **Log of each development run**: iterations, LLM calls, tokens, twin time, which attempts failed and why, and a summary table.
- **One-page write-up**: how the factory works, what it found hard, what the numbers show.
- **Scoring**: 3 seeds the factory never saw. One failure in three drops a skill from about 0.97 to 0.65, so reliability matters more
  than speed. A skill must measure its own start state. Tuned defaults are fine, values that fit only our seeds are not.
- The scorer passes only the task's own parameters. Everything else needs a default in `run()`.

## Rules
- Never show exam seeds (501-540), check seeds (100-104) or `stress_exam` specimens to the LLM, and do not tune on them.
  `factory/config.py` stops a run whose train or validation seeds overlap the exam, a task's own `check`, 100-104, 110-114 or
  900-909. `eucentric_height` uses its own exam (601-640) and check (700-704) seeds.
- A skill uses only image data and normal microscope readings. No `twin.*` calls, files, network or LLM. `factory/checker.py`
  enforces this. Do not weaken the checker to make a skill pass.
- Report failures too. Every number in `README.md` or the summary needs a file in `results/`.
- Work on your own branch and open a pull request. Do not commit `runs/` or `external/`.

## What we learned about the twin
- **Settings survive between runs**, so the factory starts a fresh twin for every evaluation. Since 17 December 2026 the official
  `prepare` also resets the column for each seed.
- **One twin per port.** The factory uses port 7530 (and 8530). A second run on the same machine needs `--port 7540`. The GUI
  twin uses 7524. Two programs on one twin spoil each other's results.
- **`find_particles` and `raster_count` move the stage exactly** since 17 December 2026. In the other tasks a move still shifts the
  view only part of the way, and the reading does not show it. Results from before that date used the old rules.
- **The view drifts** from the commanded stage position, by up to 2 um within minutes. This matters for particle positions.
- **`eucentric_height`**: errors of 18 to 45 um on seeds 1 to 5, not the 2 to 15 um in the scorer's notes. The camera image is
  almost black at the start, because the beam is off the field.
- **The aperture position survives a change of seed**, and the new error is added on top.
- **`center_c2_aperture`**: `C2.position` moves the aperture, and the image shows the beam off centre and stretched. The
  built-in `run_aperture_centering` answered "Good" without passing, so verify independently.
- **Particles are invisible in focus at 20 kx.** They show at 50 kx with about 1 um defocus.
- **`objective_astigmatism`** is an extra task by Sukriti, not in the official bench, so `pixi run bench` cannot score it:
  `factory/evaluate.py` holds its start and check (`CUSTOM`). Thon rings appear from about 125 kx.
- **An empty view is common** (holes in the film). Its image is pure shot noise: contrast (std / mean) falls as
  1 / sqrt(mean). Test for that before measuring anything. At 512 px and 0.2 s an empty view has contrast 0.022. On SrTiO3, Si3N4 and
  steel the start view is empty and the material is 10 to 32 um away.
- **Autofocus loophole:** on the official start, setting the defocus to 0 passes without an image. The factory adds a hidden
  height offset so that this fails. Do not use the loophole.
- Score with the GUI closed: the same run took 70 s with it and 29 s without.
- Atoms appear from about 660 kx, and images then take 7 to 45 s (organizers' README). The autofocus skill passes 3/3 at 660 kx and at 1050 kx.

## How the loop decides
train seeds (1-5) -> validation seeds (21-35) -> stress cases, if the task file has them -> exam seeds, once, for the best version.
The LLM sees a stage's results only when the skill reaches it. The loop stops when everything passes, after `--calls` calls, or
after three versions without improvement. A task's `stress` cases can change the specimen (`specimens`, autofocus), the
tilt backlash (`backlash`, one fresh twin per setting) or the height error (`z_offset_um`, eucentric height); see
`prepare_stress` in `factory/evaluate.py`.
