# center_c2_aperture - run 20261217-184921

- LLM: claude-opus-5-5 via Claude Code CLI (subscription login) (effort high); status: **success (score stopped improving)**
- seeds: {'train': [1, 2, 3], 'val': [51, 52, 53]}; lessons at start: 62d0da2aab1a (general: knowledge/general.md)
- iterations 3, LLM calls 4 (of which lessons update: 1; failed in transit, retried: 0), tokens in 320 / out 37266 / cache read 44349 / cache write 45570
- twin time 1.0 min, twin calls 289, wall time 5.9 min, best version v002
- score of the best version (success rate / (1 + mean s / 300)): train 0.995, holdout 0.996 (holdout = development estimate of the unseen-seed score; the real check is the organisers' bench on fresh seeds, `pixi run bench`)

| version | train | holdout | train score | holdout score | mean final error | mean s | twin calls | twin min | result / why it failed |
|---|---|---|---|---|---|---|---|---|---|
| v001 | 3/3 | 3/3 | 0.987 | 0.992 | 0.001585 | 3.9 | 139 | 0.5 | passed, score 0.9894 |
| v002 | 3/3 | 3/3 | 0.995 | 0.996 | 0.0009605 | 1.5 | 78 | 0.3 | passed, score 0.9954 |
| v003 | 3/3 | 3/3 | 0.995 | 0.995 | 0.001024 | 1.4 | 72 | 0.3 | passed, score 0.9954 |

`*` train evaluation stopped at the first failing seed (fail fast); its score counts the untested seeds as failed, so it is a lower bound.
