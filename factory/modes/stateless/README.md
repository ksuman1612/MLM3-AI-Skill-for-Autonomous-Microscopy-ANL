# `--mode stateless`

Suman Kumari's skill factory, brought in from branch `origin/skill-factory-c2-aperture` (commit `4db5a70`,
folder `skill_factory/`). She wrote everything in this folder except `cli.py`, `static_check.gate`,
`seeds.check_held_out` and this file.

This loop is the frame of `python -m factory` (see `factory/__main__.py`):

```
pixi run python -m factory all --llm cli --port 7540            # the five tasks, one fresh twin per task
pixi run python -m factory center_c2_aperture --llm cli --port 7540
pixi run python -m factory all --dry-run                        # the plan and the seed guards, no twin, no LLM
pixi run python -m factory <task> --mode single [...]           # Joseph Frimpong's loop, factory/loop.py
pixi run python -m factory <task> --mode agentic [...]          # Yuqing Huang's loop, factories/yuqing/
pixi run python -m factory.loop center_c2_aperture --mode stateless --port 7561   # still works
```

`python -m factory.loop <task>` without `--mode` is `factory/loop.py` and behaves exactly as before. Five tasks
have a file here: `center_c2_aperture`, `tem_autofocus`, `eucentric_height`, `raster_count`, and
`find_particles` (added 17 December from the shared `tasks/find_particles.yaml` and the general lessons in
`knowledge/tasks/find_particles.md`).

## What it needs

- `--llm cli` (the default when no key is set): the Claude Code CLI, logged in, as `factory/llm.py` uses it. One
  isolated `claude -p` call per draft or repair, JSON output, tokens and list price taken from that JSON. A
  camera thumbnail is written as a PNG into `cli_inputs/callNN_<tag>/` of the run folder; that folder is the CLI's
  working folder and Read, allowed there only, is its one tool. A text-only call has no tools.
- `--llm api`: `ANTHROPIC_API_KEY` in the environment, or an `ant auth login` profile, and the `anthropic`
  package, which the pixi environment does not have. `anthropic` is imported inside `ClaudeLLM`, so everything
  else works without the key and without the package.
- A free twin port. The mode starts and stops its own twin, so no twin may already be running on that port.

## How it differs from `single`

- **Stateless calls.** Every attempt is one fresh Anthropic Messages API call (streaming, prompt caching on the
  system prompt) instead of one reply from the `claude -p` CLI. There is no conversation: the whole history is
  rebuilt in each prompt.
- **One worker process per seed**, with a hard timeout, so a hanging skill cannot stall the run.
- **Held-out details are withheld.** Train seeds come back with per-seed detail; holdout seeds come back as pass
  counts and error lines only.
- **Score-improvement phase.** Once a version passes every train and holdout seed, the loop keeps asking for a
  faster skill and stops when the score no longer rises by `score_min_gain` (0.005).
- **Plateau rule.** When the final error stalls, the repair prompt asks for a systematic-bias diagnosis.
- **A seed ledger** (`runs/stateless/<task>/seed_ledger.jsonl`, summarised in `SEEDS.md`) records every seed use
  and refuses to let a seed change role between runs or cross between development and test.
- **A call tracer** counts and times the skill's microscope calls and keeps its first and last camera frames; one
  thumbnail goes back with a repair prompt.
- **Lessons** live in `knowledge/` here, not in the repository's `knowledge/`, and one call at the end of a run
  rewrites them.

## What is shared with the rest of the repository

- **The gate.** `static_check.gate` runs her `static_check.check` and then `factory/checker.py`. A file runs only
  when both accept it, so this mode can never let through what the team's strict checker rejects. Her per-task
  `forbidden_calls` still apply.
- **The twin.** `loop.run_factory` starts one twin for the whole run with `factory.twin.fresh` (portable stop,
  Windows included) on the port from `factory/config.py` or `--port`. Her code assumed a twin already running on
  7524; there is no fixed port now.
- **The seed guard.** `seeds.check_held_out` calls `factory.config.check_seeds`, so a train or holdout seed can
  never overlap the exam seeds of `tasks/<task>.yaml`, the organisers' check seeds (100-104, 110-114) or the
  comparison seeds (900-909). That guard takes inclusive ranges, so each of her seed lists is widened to its own
  span first: a span holds at least the seeds of the list, so nothing held out can slip through.

## What was kept as her own copy, and why

Her task files use a different schema (`train_seeds`/`val_seeds`/`test_seeds` lists, `truth_watch`,
`progress_key`, `hints`, `forbidden_calls`) from the repository's `tasks/*.yaml` (`seeds: {train: [a, b], ...}`,
`trace_metrics`, `error`). Unifying the two schemas tonight would have meant rewriting both loops, so her task
files stay in `tasks/` here and her lessons in `knowledge/` here. Her prompts, seed ledger, tracer, evaluator,
worker and report are hers as well: the two loops feed the LLM differently, and nothing is gained by merging them
under a deadline.

## Changes made to her logic

- A fresh twin per run instead of an assumed one, and her `evaluator.twin_reachable` precheck dropped with it.
- The strict checker added to the gate.
- The shared held-out-seed guard added before anything is created or run.
- A version that passes every seed is written to `runs/stateless/delivered/<task>.py`, not to `skills/<task>.py`:
  `skills/` is the hand-in and a person puts it there (step 8 of `CLAUDE.md`).
- `runs/` output moved under `runs/stateless/`.
- Her `python -m factory` subcommands `check`, `eval`, `report`, `llm-check` and her `specimen_check.py` were not
  ported. `--mode stateless` runs the loop only.

## Stress stage

After a version passes the holdout, the `stress:` cases of the shared `tasks/<task>.yaml` run (Justin's other
specimens, tilt backlash and larger height error, through `factory.evaluate.prepare_stress`; today
`tem_autofocus` and `eucentric_height` have them). A tilt-backlash setting gets its own fresh twin on port + 2.
A failed case blocks the score and comes back to the model in the repair prompt with its details. The
`stress_exam` cases are never read. Stress seeds are checked by the held-out guard but not written to the seed
ledger, because autofocus stress reuses train seeds 1-3 on other specimens. `stress_stage: false` turns it off.

## Not proven here

**This mode has not been run against a live LLM in this repository.** The Anthropic API key on the machine where
it was merged had no credit left, so no real call was made. Her own run earlier today, in her own tree, did work
and produced the delivered `center_c2_aperture` skill.

What is proven offline, on a fresh twin: the gate, the twin start and stop, the held-out seed guard, the
evaluation of her delivered skill on her train seeds, and the whole loop end to end with a stub client that
returns a known-good skill first and a broken one second (evidence in
`results/center_c2_aperture/stateless_mode_check/`).

Since 17 December the CLI backend, `python -m factory`, find_particles and the stress stage are checked the same
way (evidence in `results/stateless_frame_check/`). No real `claude -p` call was made either: whether the CLI
accepts these exact flags with this model name and effort, and whether the model opens the PNG with Read, are
unproven.

What stays unproven: the real `anthropic` call path in `llm.py` (streaming, prompt caching, `output_config`
effort, the fallback beta, the retry on a dropped stream against a real endpoint), whether a real model's reply
parses and passes the gate, the repair and plateau prompts as a model reads them, the image feedback block as the
API accepts it, and the distill call that rewrites `knowledge/`.
