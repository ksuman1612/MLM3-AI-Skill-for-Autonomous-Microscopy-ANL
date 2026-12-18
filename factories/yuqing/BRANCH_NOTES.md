# skill_factory on this branch

A copy of the skill factory developed in a checkout of the organisers' repository (`MLM3_Challenges/skill_factory`,
local branch `skill-factory`, organisers' main `e87da64`, EDMORE main `4d8f5d6`). It is separate from this repository's
`factory/`.

## Run it
No longer as written below: see `README.md`, which this branch added. `mlm3` and EDMORE now come from the
environment (pixi's activation sets `PYTHONPATH` and `EDMORE`), so the folder no longer has to sit inside
`MLM3_Challenges/`, and `--port` chooses the twin port. From `factories/yuqing/`:

    pixi run python -m factory run --task all --config configs/v5.json [--port 7540]
    pixi run python -m factory bench skills --first-seed N --seeds K --fresh-twin [--port 7540]
    pixi run python -m factory.lessons collect && pixi run python -m factory.lessons propose

LLM calls are `claude -p --bare` (API key or cloud provider). With a Claude Code subscription login set
`FACTORY_CLAUDE_BARE=0`. Developer model `claude-opus-5-5`, reviewer `claude-sonnet-5-5` (configs/*.json).

## What is here
- `factory/`: loop, runner, workbench tool, reviewer, lessons step, prompts (`prompts/tem_primer_v5.md` is the current
  primer), configs v0-v5.
- `skills/`: current hand-in candidate. v4 `tem_autofocus`, `eucentric_height`, `find_particles`, `raster_count`, and
  `center_c2_aperture` = v4 attempt 06, which the factory never accepted (no stored constant; see PROVENANCE).
  `skills/result.json`: organisers' new bench, seeds 800-809, score 0.965.
- `factory_runs/`: per run `log.jsonl` (every LLM call with turns, tokens and cost, every twin run), `summary.json`,
  `config.json`, prompts and the skill files each run produced. `PROVENANCE.md` explains each folder. Transcripts,
  workspaces and attempt folders are not included (5.7 GB). Local paths in the logs are shown as `<local>/`.
- `knowledge/INSTRUMENT_NOTES.md`: instrument notes kept across runs (gated by the reviewer).
- `lessons/`: failure records from development seeds and the principles proposed from them (`proposals.md`); one of
  them was added to the v5 primer.
- The v5 run (started 2026-12-17 13:10) is still running and not included yet.
