# eucentric_height - run 20261217-185710

- LLM: claude-opus-5-5 via Claude Code CLI (subscription login) (effort high); status: **success (score stopped improving)**
- seeds: {'train': [1, 2, 3], 'val': [51, 52, 53]}; lessons at start: 5106e8b3f251 (general: knowledge/general.md)
- iterations 4, LLM calls 5 (of which lessons update: 1; failed in transit, retried: 0), tokens in 322 / out 55972 / cache read 61912 / cache write 67803
- twin time 10.0 min, twin calls 1633, wall time 18.1 min, best version v003
- score of the best version (success rate / (1 + mean s / 300)): train 0.994, holdout 0.994 (holdout = development estimate of the unseen-seed score; the real check is the organisers' bench on fresh seeds, `pixi run bench`)

| version | train | holdout | train score | holdout score | mean final error | mean s | twin calls | twin min | result / why it failed |
|---|---|---|---|---|---|---|---|---|---|
| v001 | 3/3 | 3/3 | 0.986 | 0.986 | 0.04153 | 4.2 | 114 | 0.7 | stress 6/12 |
| v002 | 3/3 | 3/3 | 0.991 | 0.993 | 0.04815 | 2.8 | 72 | 0.6 | stress 11/12 |
| v003 | 3/3 | 3/3 | 0.994 | 0.994 | 0.02553 | 1.8 | 70 | 0.4 | passed, score 0.9937 |
| v004 | 3/3 | 3/3 | 0.994 | 0.993 | 0.01625 | 1.9 | 70 | 0.4 | passed, score 0.9937 |

`*` train evaluation stopped at the first failing seed (fail fast); its score counts the untested seeds as failed, so it is a lower bound.
