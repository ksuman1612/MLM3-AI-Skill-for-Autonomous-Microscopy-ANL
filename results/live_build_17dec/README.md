# First live build with the merged factory, 17 December 2026 (19:49 to 21:00 EST)

`python -m factory.build_all --tasks all --llm cli --jobs 5`: five tasks at once on one Mac, model `claude-opus-5-5` (effort high)
through the Claude Code CLI. Suman's loop builds; another loop takes over when it delivers nothing.
Numbers: `stateless/<task>/<run>/run.json`, `single/<run>/ledger.json`. Dollar figures are list prices; the calls ran on a subscription.

## Suman's loop

| Task | Run | Versions | LLM calls | Tokens in / out | Twin time | List price | Outcome |
|---|---|---|---|---|---|---|---|
| `center_c2_aperture` | 184921 | 3 | 4 | 90 k / 37 k | 1.0 min | $1.12 | delivered v2 |
| `eucentric_height` | 184921 | 1 | 1 | - | - | - | crashed in the stress stage (port clash, harness bug) |
| `eucentric_height` | 185710 | 4 | 5 | 130 k / 56 k | 10.0 min | $1.68 | delivered v3, 12/12 stress cases |
| `find_particles` | 184921 | 6 | 7 | 210 k / 160 k | 15.6 min | $4.20 | delivered v5 |
| `raster_count` | 184921 | 7 | 8 | 338 k / 178 k | 6.6 min | $4.90 | delivered v6 |
| `tem_autofocus` | 184921 | 1 | 1 | 7 k / 13 k | 1.9 min | $0.31 | stopped: a stress case could not be set up (harness bug) |
| `tem_autofocus` | 185710 | 7 finished | 7 | 375 k / 179 k | 34.0 min | $5.11 | nothing delivered: best 8/9 stress cases, stopped by us at 21:00 |

What failed on the way: `raster_count` v1 and v2 miscounted seed 1 by 27 %; `find_particles` v2, v3 and v6 failed one of three
held-out starts; `eucentric_height` v1 and v2 failed 6 and 1 of 12 stress cases; every `tem_autofocus` version passed the ordinary
starts (train 3/3, held-out 3/3) and failed stress cases on other specimens.

## Fallback loops, started by build_all

- **Yuqing's loop** crashed at start for `eucentric_height` and `tem_autofocus` (missing example file, fixed since). A second try stopped
  at once because her loop asked Claude for an API key; it now uses the Claude Code login when no key is set. The third try, on
  `center_c2_aperture` alone with Suman's loop switched off, delivered a skill: 1 session of 39 turns, 13 workbench runs, 384 s twin time,
  review "clean", $1.78 list price with the reviews, 10/10 and 0.975 on seeds 900-909. Files: `agentic_center_c2_aperture/`. With the
  login instead of a key, the session also loads the Claude Code settings of the machine it runs on.
- **Joseph's loop** ran for both: `eucentric_height` 3 calls, v03 chosen, exam 100 %, 0.987; `tem_autofocus` 9 calls, nothing
  chosen, 67 % of the stress cases.

## Harness bugs this run found (fixed in b9a8e6d)

A stress case the bench cannot set up stopped the whole run; parallel tasks had neighbouring ports while the stress twin uses
port + 2; Yuqing's loop looked for an example file that is not in this repository.

## New skills against the hand-in, seeds 900-909

Organizers' scorer, one skill at a time, fresh twin each, no build running (`compare_900-909.json`, `compare_script.py`).

| Task | Hand-in | Suman's loop, live | Joseph's loop, live |
|---|---|---|---|
| `raster_count` | 10/10, 0.979, 6.4 s, largest error 1.5 % | 10/10, 0.987, 3.9 s, largest error 5.5 % | - |
| `eucentric_height` | 10/10, 0.994, 1.7 s | 10/10, 0.994, 1.7 s | 10/10, 0.990, 3.1 s |
| `center_c2_aperture` | 10/10, 0.995, 1.4 s | 10/10, 0.995, 1.4 s | - |
| `tem_autofocus` | 10/10, 0.998, 0.7 s | - | - |
| `find_particles` | 10/10, 0.938, 19.8 s, lowest F1 0.80 | **9/10**, 0.850, 17.7 s, F1 0.593 on seed 906 (limit 0.60) | - |

The new `eucentric_height` was also run once on the official starts: 5/5 on 100-104 (0.994) and 5/5 on 110-114 (0.994),
`new_eucentric_official_*.json`.

Left out of this folder: images, twin logs and the per-seed files; long traces are cut from `run.json`.
