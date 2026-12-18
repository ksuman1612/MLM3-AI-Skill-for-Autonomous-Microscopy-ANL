# One command builds all five

```
pixi run python -m factory.build_all                      # build all five, pick the best per task, report only
pixi run python -m factory.build_all --install            # same, then copy the winners to skills/
pixi run python -m factory.build_all --no-build           # no LLM: choose among the skills already in the repository
pixi run python -m factory.build_all --escalate always    # run both loops on every task, for comparison
pixi run python -m factory.build_all --dry-run            # print the loop commands, run nothing
```

Options: `--tasks` (default all), `--select-seeds 900-909`, `--port 7601`, `--jobs N` (tasks in parallel, task i on port
`--port + i`), `--llm cli|api|auto` (passed to Suman's loop as `--llm`; omitted: her default), `--out`.

## What it does

1. **Build.** Each task starts with the loop that has the best record on it (`FIRST` in `factory/build_all.py`): `find_particles` with Yuqing's,
   every other task, also a new one, with Suman Kumari's. If the first loop delivers nothing, the other one runs. The text below
   describes the default order. Suman's: `python -m factory <task>`. When it
   does not deliver a skill that passes its train and holdout seeds (exit code not 0, or no new
   `runs/stateless/delivered/<task>.py`), the task escalates to Yuqing Huang's agentic loop (`factories/yuqing`,
   `python -m factory run --task all --tasks <task> --config configs/v5.json`, on a fresh twin that build_all starts, since
   her `run` starts none). Joseph Frimpong's single loop is not in the chain (`python -m factory <task> --mode single`). Each loop runs through its
   own command line and keeps its own logic. Each product is copied to
   `runs/build_all/<stamp>/<task>/candidates/<loop>.py`. A loop that fails or makes nothing is recorded, not fatal.
2. **Gate.** `factory/checker.py` on every candidate. A rejected candidate is listed with the reason and never scored.
3. **Select.** The organizers' scorer (`mlm3.skills.evaluate`) on each gated candidate, seeds 900-909, a fresh twin per
   candidate in its own process. Rank: success rate, then score, then mean time. On a full tie the earlier candidate wins,
   so a new skill must beat the incumbent. A candidate with the same bytes as an earlier one is scored once.
4. **Deliver.** `selection.md` and `selection.json` in the run folder: every candidate, its origin, gate result, passes,
   score, time, the winner and why. `--install` copies the winners to `skills/` and the report to `results/build_all/`.
   Without `--install`, `skills/` is never touched.

`--no-build` candidates, in tie order: `skills/<task>.py` (the hand-in), `results/<task>/previous_handin/<task>.py`
(Joseph's earlier set), `factories/yuqing/skills/<task>.py` (Yuqing's originals) and `runs/stateless/delivered/<task>.py`.

## Seeds

900-909 are the **selection** seeds (`SELECTION` in `factory/config.py`). They are scored, never trained on:
`check_seeds` still stops any loop whose train or validation seeds touch them, and `check_selection` stops build_all when a
selection seed is also a task's train, validation, exam or check seed.

## Why this order per task

`find_particles` goes straight to Yuqing's loop: Suman's found no working skill in the comparison and passed 9 of 10 in the live build, while
the hand-in from Yuqing's passes 10 of 10. Yuqing's loop is no certainty there: from scratch on 17 December it reached 3 of 5 held-out starts.
`raster_count` stays with Suman's: live 0.987 against 0.979 for the hand-in from Yuqing's, though with a larger count error (5.5 % against
1.5 %). The routing is checked by `tests/test_build_all.py` and a dry run, not by a live build.

Measured on seeds 900-909 (`results/factory_comparison/raw/`, `docs/factory_comparison/index.html`): Suman's loop gave the
best skill for `center_c2_aperture`, `eucentric_height` and `tem_autofocus`; Yuqing's for `find_particles` and
`raster_count`; Joseph's was never best but the most robust on `find_particles` builds. No loop wins everywhere, so
build_all keeps every product and lets the scorer choose.

## What was proven on 17 December 2026, and what was not

Proven:

- **Selection, no build** (`--no-build --tasks all --jobs 5`, seeds 900-909, ports 7601-7605):
  `results/build_all/no_build_check/selection.md`. It picks the current hand-in `skills/*.py` for all five tasks, the same
  picks we made by hand. The gate rejects Yuqing's original `eucentric_height` and `find_particles` (they load a sibling
  file through `importlib` and `pathlib`). Her original `raster_count` is byte-identical to the hand-in, so it was scored
  once. Joseph's earlier `find_particles` passed 9 of 10; the hand-in passed 10 of 10.
- **Build stage wiring** with the stub LLM (`--tasks center_c2_aperture --llm-stub`, port 7606):
  `results/build_all/stub_check/`. Suman's loop ran as a child process, delivered
  `runs/stateless/delivered/center_c2_aperture.py` with exit code 0, build_all collected it as a candidate, did not
  escalate, gated it and scored it (10/10 on 900-909).
- **Escalation commands**: `--dry-run --escalate always` printed the command lines of all three loops, when Joseph's was still in the chain
  (`results/build_all/dry_run_find_particles.txt`). Each was checked against its CLI's `--help`; the stateless one also
  with its own `--dry-run`.
- `tests/test_build_all.py`: ranking, gate, seed roles and commands, offline.

**Live build** with real LLM calls: `results/live_build_17dec/README.md`. Suman's loop delivered four of five tasks and Joseph's loop ran as the
fallback. Yuqing's loop then completed a build of
`center_c2_aperture` from build_all (`results/live_build_17dec/agentic_center_c2_aperture/`); that run had Suman's loop switched off, so the handover itself
ran live only in the first build, where her loop crashed at start. The `--jobs 5` run scored five tasks
at the same time on one Mac, so its mean times are about twice those of a lone run (center_c2_aperture: 2.8 s there,
1.4 s alone in the stub check); candidates of one task were scored one after another, so the ranking within a task is
fair, but compare times across runs with care. The scorer runs 900-909 only; the stress cases of the task files (where
the earlier hand-in `eucentric_height` failed the +150 um case on seed 6) are not part of the selection.
