# Development log of the hand-in `skills/find_particles.py`

The hand-in file is Yuqing Huang's `find_particles` skill from her factory run `20261217-045338_v4_all` (branch
`skill-factory-particles`, commit `5d82dd6`, folder `skill_factory/factory_runs/20261217-045338_v4_all/find_particles/`),
with her `raster_count` skill from the same run pasted in by hand. No run produced the single file we hand in.

## Where the file comes from

- Her `find_particles.py` has sha256 `33ab3bb040a2...`. At `5d82dd6` the same bytes sit in
  `skill_factory/factory_runs/20261217-045338_v4_all/skills/find_particles.py`, the skill this run wrote, and in
  `skill_factory/skills/find_particles.py` (later bench copies of the v4 set hold them too).
- At run time her file loaded its sibling `raster_count.py` from disk for twelve helpers (defocus, view shift, imaging).
  That sibling (`5afd81dc490f...`) came from the same v4 run, 40 minutes earlier; its log is in
  [`../../raster_count/development_log/`](../../raster_count/development_log/README.md). The find_particles session was
  told the sibling existed and used it; the reviewer's reply in the log mentions "the `raster_count` sibling helpers".
- **Hand edit with no run log.** Our `skills/find_particles.py` (sha256 `0ea641077fcb...`) is her file with the disk
  load removed and her `raster_count.py` pasted in verbatim inside a function, because `factory/checker.py` rejects
  `importlib`, `pathlib` and `__file__`. It is not factory output. The diff, the build script and the check that it
  behaves the same are in [`../equivalence_single_file/`](../equivalence_single_file/) and
  [`../README.md`](../README.md).
- Her factory is agentic: one LLM call is one Claude Code session that writes probes, runs them on the twin, and writes
  the skill. The factory then scores it on dev, held-out and final seeds, and a second model reviews it for rule breaks.
  See her [`PROVENANCE.md`](yuqing_20261217-045338_v4_all/PROVENANCE.md).

## Summary table

Numbers for the find_particles part of the run. Add the raster_count part (1 call, 11.7 M / 126 k tokens, 656 s of twin
time) for the whole cost of the code in the hand-in file.

| | value | source |
|---|---|---|
| iterations (attempts) | 1, accepted at the first attempt | [`summary.json`](yuqing_20261217-045338_v4_all/find_particles/summary.json) |
| LLM calls | 1 skill-writing session (188 turns, 3170 s) + 1 review call | [`summary.json`](yuqing_20261217-045338_v4_all/find_particles/summary.json) |
| model | `claude-opus-5-5` writes; `claude-sonnet-5-5` reviews | [`config.json`](yuqing_20261217-045338_v4_all/find_particles/config.json) |
| tokens | in 11,337,447 (cache reads and writes included, `skill_factory/factory/llm.py:130` at `5d82dd6`), out 116,675; review 19,220 | [`summary.json`](yuqing_20261217-045338_v4_all/find_particles/summary.json) |
| cost | $5.71 + $0.05 review | [`summary.json`](yuqing_20261217-045338_v4_all/find_particles/summary.json) |
| twin time | 1446.3 s as the factory reports it (`twin_seconds_dev`); 1619 s (27.0 min) summed over all twin events of the log: 1093.8 s in 27 workbench runs, 182.0 s dev, 170.5 s held-out, 172.7 s final | [`summary.json`](yuqing_20261217-045338_v4_all/find_particles/summary.json), [`log.jsonl`](yuqing_20261217-045338_v4_all/find_particles/log.jsonl) |
| success in the run | dev 5/5 (seeds 1-5, F1 0.86-0.97), held-out 5/5 (seeds 60-64, F1 0.73-0.93), final 5/5 (seeds 110-114, F1 0.76-0.96), final score 0.912, 29.0 s per start | [`summary.json`](yuqing_20261217-045338_v4_all/find_particles/summary.json), [`log.jsonl`](yuqing_20261217-045338_v4_all/find_particles/log.jsonl) |
| the organisers' check on the same 15 runs | 0/15 (F1 0.00-0.03) | [`log.jsonl`](yuqing_20261217-045338_v4_all/find_particles/log.jsonl), `organisers_check` of each `twin_run` |
| final success rate, official bench | 10/10 on neutral seeds 900-909, score 0.9380 (her two-file original) | [`result_900-909.json`](../../official_17dec/neutral_900-909/yuqing/existing3/result_900-909.json) |

The 0/15 is not a skill failure. Until 17 December the organisers' key was centred on the stage reading while the twin
moved the stage only part of the way, so true positions missed the key by the hidden offset (her
[`PROVENANCE.md`](yuqing_20261217-045338_v4_all/PROVENANCE.md), "find_particles 0/5 everywhere" and "find_particles on the
real image"). The organisers changed that on 17 December, and the official bench above ran under the new rules.

## Which attempts failed and why

There was one attempt and it was accepted. Inside it, the session ran 27 scripts on the twin
([`log.jsonl`](yuqing_20261217-045338_v4_all/find_particles/log.jsonl), events `tool_twin_run`):

- 5 probe runs (`probe1.py` to `probe3.py`). A probe measures something and returns no check verdict, so the log marks
  all of them `ok: false`.
- 22 test runs of `find_particles.py`, 21 passed. The one failure was seed 3 at 08:31: 254 found against 226 true, F1
  0.09, so nearly all positions were wrong. The next run of seed 3 (08:34) gave F1 0.86, and every later run passed.
- Dev, held-out and final evaluation by the factory: 15/15 passed against the true positions. The reviewer's verdict was
  `clean`, with no findings.

## Earlier runs of the same task (not copied)

Her factory changed version by hand between runs; each run starts a new skill from the task text. The hand-in comes
from v4 only. All her find_particles runs, at `5d82dd6` under `skill_factory/factory_runs/`:

| run | status | LLM calls | tokens in / out | twin s (dev) | final | cost |
|---|---|---|---|---|---|---|
| `20261216-051037_v1_find_particles` | unfinished: no progress in 5 attempts | 7 | 469,513 / 92,460 | 183.3 | - | $2.69 |
| `20261216-060451_v1_find_particles` | unfinished: no progress in 5 attempts | 11 | 1,091,573 / 201,724 | 810.3 | - | $5.92 |
| `20261216-081113_v1_find_particles`, `-081132_`, `-114016_` | no `summary.json` (stopped early) | - | - | - | - | - |
| `20261216-120920_v2_all/find_particles` | accepted | 2 | 1,903,708 / 24,209 | 3075.6 | 5/5, 0.86 | $1.66 |
| `20261216-165147_v3_all/find_particles` | accepted | 1 | 14,429,612 / 1,193 | 2042.0 | 5/5, 0.872 | $5.28 |
| `20261217-045338_v4_all/find_particles` (hand-in) | accepted | 1 | 11,337,447 / 116,675 | 1446.3 | 5/5, 0.912 | $5.71 |
| `20261217-102347_v4.1_find_particles` | accepted | 1 | 12,536,535 / 1,011 | 1747.3 | 5/5, 0.877 | $3.72 |

Values from each run's `summary.json`. Her `PROVENANCE.md` says the v1 runs were given hand-written spec files with
operator knowledge, so only v2 and later are the general-factory setting, and that costs of calls that timed out are
lower bounds. The v4.1 session hit the 1-hour limit, so its 1,011 output tokens and $3.72 are lower bounds (v4.1 entry);
v3's 1,193 output tokens look like the same case, but that is our guess.

## Files

- `yuqing_20261217-045338_v4_all/find_particles/`: `config.json`, `system_prompt.md`, `prompt_01_draft.md`,
  `audit_01_prompt.md`, `log.jsonl` (every twin run, the LLM reply and the review), `summary.json`.
- `yuqing_20261217-045338_v4_all/PROVENANCE.md`: her notes on every run and bench.
- `yuqing_20261217-045338_v4_all/skills_knowledge/INSTRUMENT_NOTES.md`: the notes the run's sessions wrote.
- Left out: images and the session workspace. Absolute home paths are replaced by `<home>`.
