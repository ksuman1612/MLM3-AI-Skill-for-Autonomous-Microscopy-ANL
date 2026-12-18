# Development log of the hand-in `skills/raster_count.py`

The hand-in file was made by Yuqing Huang's factory, run `20261217-045338_v4_all`, task `raster_count` (branch
`skill-factory-particles`, commit `5d82dd6`, folder `skill_factory/factory_runs/20261217-045338_v4_all/raster_count/`).
No hand edit followed.

## Where the file comes from

- Our `skills/raster_count.py` has sha256 `5afd81dc490f...`
  ([`sha_identity.txt`](../../official_17dec/neutral_900-909/sha_identity.txt)). At `5d82dd6` the same bytes sit in
  `skill_factory/factory_runs/20261217-045338_v4_all/skills/raster_count.py`, the skill this run wrote, and in
  `skill_factory/skills/raster_count.py`. No other run folder of hers holds these bytes, apart from later bench copies
  of the same v4 set (`organisers_bench_320-329/v4/`, `organisers_bench_new_rules_320-329/v4/`, `fallback_v4_c2a06/set/`).
- Her factory is agentic: one LLM call is one Claude Code session that writes probes, runs them on the twin, and writes the
  skill. The factory then scores the skill on dev, held-out and final seeds, and a second model reviews it for rule
  breaks. See her [`PROVENANCE.md`](yuqing_20261217-045338_v4_all/PROVENANCE.md).

## Summary table

| | value | source |
|---|---|---|
| iterations (attempts) | 1, accepted at the first attempt | [`summary.json`](yuqing_20261217-045338_v4_all/raster_count/summary.json) |
| LLM calls | 1 skill-writing session (129 turns, 2381 s) + 1 review call | [`summary.json`](yuqing_20261217-045338_v4_all/raster_count/summary.json) |
| model | `claude-opus-5-5` writes; `claude-sonnet-5-5` reviews | [`config.json`](yuqing_20261217-045338_v4_all/raster_count/config.json) |
| tokens | in 11,690,451 (cache reads and writes included, `skill_factory/factory/llm.py:130` at `5d82dd6`), out 126,085; review 18,653 | [`summary.json`](yuqing_20261217-045338_v4_all/raster_count/summary.json) |
| cost | $5.82 + $0.05 review | [`summary.json`](yuqing_20261217-045338_v4_all/raster_count/summary.json) |
| twin time | 614.0 s as the factory reports it (`twin_seconds_dev`); 656 s (10.9 min) summed over all twin events of the log: 517.0 s in 45 workbench runs, 53.0 s dev, 44.0 s held-out, 42.4 s final | [`summary.json`](yuqing_20261217-045338_v4_all/raster_count/summary.json), [`log.jsonl`](yuqing_20261217-045338_v4_all/raster_count/log.jsonl) |
| success in the run | dev 5/5 (seeds 1-5), held-out 5/5 (seeds 60-64), final 5/5 (seeds 110-114, run in a row on one twin), final score 0.981, 5.7 s per start | [`summary.json`](yuqing_20261217-045338_v4_all/raster_count/summary.json), [`log.jsonl`](yuqing_20261217-045338_v4_all/raster_count/log.jsonl) |
| the organisers' check on the same 15 runs | 12/15 (failed dev 2, final 111 and 114: count 15 to 22 % above the key) | [`log.jsonl`](yuqing_20261217-045338_v4_all/raster_count/log.jsonl), `organisers_check` of each `twin_run` |
| final success rate, official bench | 10/10 on neutral seeds 900-909, score 0.9783 | [`result_900-909.json`](../../official_17dec/neutral_900-909/yuqing/existing3/result_900-909.json) |

The run's "true" count and the organisers' key differed during development because the twin then moved the stage only
part of the way; the organisers fixed that on 17 December (see the project `CLAUDE.md`), and the official bench above ran
under the new rules.

## Which attempts failed and why

There was one attempt and it was accepted. Inside it, the session ran 45 scripts on the twin
([`log.jsonl`](yuqing_20261217-045338_v4_all/raster_count/log.jsonl), events `tool_twin_run`):

- 18 probe runs. A probe measures something and returns no check verdict, so the log marks all of them `ok: false`. Two
  of them crashed: `probe1.py` passed `region_nm` twice (`TypeError`), and `probe2.py` tried to tilt the stage, which the
  task forbids (`PermissionError: stage tilt is never-touch for this task`).
- 27 test runs of `raster_count.py`, 17 passed. The 10 failures, in order:
  - 6 runs between 07:34 and 07:45 counted 0 particles: the first drafts found nothing.
  - 4 runs on seed 4 between 08:00 and 08:07 counted 256, 144, 108 and 0 against about 200-237 true: seed 4 was the hard
    start. The draft after 08:08 passed it and every later run.
- Dev, held-out and final evaluation by the factory: 15/15 passed. The reviewer's verdict was `clean`, with no findings.

## Earlier runs of the same task (not copied)

Her factory changed version by hand between runs (v2, v3, v4, v4.1); each run starts a new skill from the task text.
The hand-in comes from v4 only. Earlier and later runs, at `5d82dd6` under `skill_factory/factory_runs/`:

| run | status | LLM calls | tokens in / out | twin s (dev) | final | cost |
|---|---|---|---|---|---|---|
| `20261216-120920_v2_all/raster_count` | accepted | 1 | 2,719,810 / 68,383 | 1734.9 | 5/5, 0.94 | $2.50 |
| `20261216-165147_v3_all/raster_count` | accepted | 1 | 10,423,720 / 123,150 | 1155.6 | 5/5, 0.974 | $5.56 |
| `20261217-045338_v4_all/raster_count` (hand-in) | accepted | 1 | 11,690,451 / 126,085 | 614.0 | 5/5, 0.981 | $5.82 |
| `20261217-113658_v4.1_raster_count` | accepted | 1 | 13,169,634 / 137,228 | 885.4 | 5/5, 0.965 | $6.59 |

Values from each run's `summary.json`. The later v4.1 run missed one held-out seed (seed 64: 89 counted vs 63) and took
9-13 s per start ([`PROVENANCE.md`](yuqing_20261217-045338_v4_all/PROVENANCE.md), v4.1 entry); the hand-in kept the v4 file.

## Files

- `yuqing_20261217-045338_v4_all/raster_count/`: `config.json`, `system_prompt.md`, `prompt_01_draft.md`,
  `audit_01_prompt.md`, `log.jsonl` (every twin run, the LLM reply and the review), `summary.json`.
- `yuqing_20261217-045338_v4_all/PROVENANCE.md`: her notes on every run and bench.
- `yuqing_20261217-045338_v4_all/skills_knowledge/INSTRUMENT_NOTES.md`: the notes the run's sessions wrote.
- Left out: images and the session workspace. Absolute home paths are replaced by `<home>`.
