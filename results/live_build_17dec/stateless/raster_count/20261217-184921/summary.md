# raster_count - run 20261217-184921

- LLM: claude-opus-5-5 via Claude Code CLI (subscription login) (effort high); status: **success (score stopped improving)**
- seeds: {'train': [1, 2, 3], 'val': [51, 52, 53]}; lessons at start: 7d1312f8d236 (general: knowledge/general.md)
- iterations 7, LLM calls 8 (of which lessons update: 1; failed in transit, retried: 0), tokens in 952 / out 178320 / cache read 174642 / cache write 162446
- twin time 6.6 min, twin calls 1215, wall time 29.8 min, best version v006
- score of the best version (success rate / (1 + mean s / 300)): train 0.978, holdout 0.986 (holdout = development estimate of the unseen-seed score; the real check is the organisers' bench on fresh seeds, `pixi run bench`)

| version | train | holdout | train score | holdout score | mean final error | mean s | twin calls | twin min | result / why it failed |
|---|---|---|---|---|---|---|---|---|---|
| v001 | 0/3* | - | 0.000* | - | 0.2658 | 17.1 | 63 | 0.3 | seed 1: {"true": 222, "count": 163, "relative_error": 0.26576576576576577} |
| v002 | 0/3* | - | 0.000* | - | 0.2658 | 13.1 | 39 | 0.3 | seed 1: {"true": 222, "count": 281, "relative_error": 0.26576576576576577} |
| v003 | 3/3 | 3/3 | 0.958 | 0.955 | 0.05806 | 13.1 | 246 | 1.6 | passed, score 0.9563 |
| v004 | 3/3 | 3/3 | 0.965 | 0.964 | 0.0449 | 10.8 | 198 | 1.3 | passed, score 0.9649 |
| v005 | 3/3 | 3/3 | 0.965 | 0.982 | 0.03662 | 11.0 | 248 | 1.0 | passed, score 0.9731 |
| v006 | 3/3 | 3/3 | 0.978 | 0.986 | 0.04693 | 6.7 | 181 | 0.7 | passed, score 0.9820 |
| v007 | 3/3 | 3/3 | 0.964 | 0.965 | 0.02691 | 11.1 | 240 | 1.3 | passed, score 0.9649 |

`*` train evaluation stopped at the first failing seed (fail fast); its score counts the untested seeds as failed, so it is a lower bound.
