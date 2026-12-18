# Skill factory: how one skill is made (v4 / v4.1)

The factory turns a **task description plus its check** into a tested skill file (`<task>.py`, `run(microscope, **params)`)
for the TEM twin. Nobody edits code or prompts per task. This page covers making one skill. It leaves out the outer
loop (`optimize.py`) that compares factory versions.

## Inputs

| Input | Where | Notes |
|---|---|---|
| Task text, parameters, return format | `tasks.py` (`row`, `params`, `returns`) | taken from the challenge README |
| Check (pass/fail per seed) | `mlm3/skills.py` `prepare` + `check` | the organisers' bench, unchanged |
| Operator approval (optional) | `tasks.py` `approved` | e.g. "the C2 beam walk may be stored as a calibration"; shown to developer and reviewer |
| General TEM knowledge | `prompts/tem_primer.md` (v4.1: `tem_primer_v4_1.md`) | operator-reviewed; written as hypotheses to check |
| Instrument notes | `skills/knowledge/INSTRUMENT_NOTES.md` | facts the factory measured on earlier tasks, carried forward |
| Accepted sibling skills | `skills/*.py` | may be called, e.g. find_particles calling tem_autofocus |

## Workflow

```
task text + check
      |
      v
1. Workspace     system prompt + example skill + primer + instrument notes + sibling skills
      |
      v
2. Draft         ONE LLM call (Opus). Its system prompt tells it to read TEM_PRIMER.md and
                 INSTRUMENT_NOTES.md first (every v3/v4 draft did). Then it works on its own at the workbench:
                   ../tool probe   try code on the twin (real start state of a dev seed, saves frames + truth)
                   ../tool test    run the skill exactly as the bench does, with its verdict
                   ../tool offline analyse saved frames, no microscope
                 Twin budget 3600 s per task. Forbidden controls raise errors. Held-out/final seeds are never visible.
      |
      v
3. Static check  syntax, skill format, allowed imports, no twin-only calls (no twin time)
      |
      v
4. Dev seeds 1-5 varied starts: column redrawn, specimen up to +/-150 um off eucentric height.
                 Seed 1 runs alone first; if it fails, stop and repair.  Need 5/5.
      |
      v
5. Held-out 60-64  run back to back on one twin, as the organisers' bench does; only the pass count is fed back.
                 Need 4/5.
      |
      v
6. Review        cheaper LLM (Sonnet), read-only: hard-coded answers, reading the truth, gaming the check,
                 forbidden controls, no measurement.
                   clean   -> accept
                   suspect -> one repair round, then accepted with a flag
                   cheat   -> not accepted; repair
      |
      v
7. Accept        skill + updated instrument notes written to the run folder
                 (skills/ changes only with --deliver)
      |
      v
8. Final 110-114 run back to back, reported only, never fed back
```

**Repair loop** (only if step 3, 4, 5 or 6 fails): one more LLM call, a fresh session with the same system prompt
and workspace (so it also reads the primer and notes; every v3/v4 repair did), gets the evidence (per-seed result, error, a
per-frame trace for dev seeds, the held-out pass count, the reviewer's points) and the history of earlier attempts.
A worse attempt is reverted to the best one. The loop stops after 3 attempts without progress or 8 in total.

## Settings (`configs/v4.json`; v4.1 changes only the primer)

| Setting | Value | Why |
|---|---|---|
| model / reviewer | claude-opus-5-5 / claude-sonnet-5-5 | review is a cheap read |
| dev / held-out / final seeds | 1-5 / 60-64 / 110-114 | separate blocks; held-out and final details are never fed back |
| accept | dev 5/5 and held-out 4/5 | |
| dev start height | uniform +/-150 um | bench starts reach 50-145 um |
| held-out and final | back to back, no reset | each run inherits the previous end state, like the bench |
| parameter tuner | off | tuned values lost passes on the bench |
| run timeout | 900 s per seed | |

## Outputs (per run, `factory_runs/<time>_<version>_<task>/`)

- `skills/<task>.py`: the accepted skill. `attempts/`: every version tried.
- `log.jsonl`: every LLM call (turns, tokens, cost) and every twin run (seconds, frames, stage moves, result).
- `summary.json`: status, LLM calls, turns, cost, twin time, held-out and final pass rates, reviewer verdict.
- `prompt_*.md`, `transcript_*.jsonl`, `audit_*`: everything the LLMs saw and wrote.

## Run

```
python -m factory run --task find_particles --config configs/v4_1.json      # one task
python -m factory run --task all --config configs/v4_1.json                 # all tasks in order, siblings from this run
python -m factory run --task all --config configs/v4_1.json --deliver       # also copy accepted skills to skills/
```

Needs the twin running (port 7524, or another one with `--port`) and `mlm3` plus `EDMORE` reachable; in this
repository `pixi run` sets both. On a Mac, wrap long runs in `caffeinate -dims` if you have it.

## Known limits

- The organisers' find_particles key ignores the twin's hidden stage error, so the bench scores about 0 for any
  skill. The factory's own check therefore scores find_particles in the true view (`evaluations.py`).
  See `../NOTE_TO_ORGANISERS_draft.md`.
- The cost is mostly the developer's turns at the workbench (in v4: 33-188 turns, $1.5-7 per task).
