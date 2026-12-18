# find_particles - run 20261217-184921

- LLM: claude-opus-5-5 via Claude Code CLI (subscription login) (effort high); status: **success (score stopped improving)**
- seeds: {'train': [1, 2, 3], 'val': [21, 22, 23]}; lessons at start: c02c8f612c02 (general: knowledge/general.md)
- iterations 6, LLM calls 7 (of which lessons update: 1; failed in transit, retried: 0), tokens in 482 / out 160447 / cache read 88462 / cache write 121008
- twin time 15.6 min, twin calls 966, wall time 36.5 min, best version v005
- score of the best version (success rate / (1 + mean s / 300)): train 0.934, holdout 0.940 (holdout = development estimate of the unseen-seed score; the real check is the organisers' bench on fresh seeds, `pixi run bench`)

| version | train | holdout | train score | holdout score | mean final error | mean s | twin calls | twin min | result / why it failed |
|---|---|---|---|---|---|---|---|---|---|
| v001 | static_fail | - | - | - | - | - | - | - | factory/checker.py: line 514: setattr is not allowed; factory/checker.py: line 515: setattr is not allowed; factory/chec |
| v002 | 3/3 | 2/3 | 0.903 | 0.607 | 0.192 | 32.3 | 207 | 3.4 | holdout 2/3 |
| v003 | 3/3 | 2/3 | 0.880 | 0.592 | 0.1503 | 40.7 | 216 | 4.2 | holdout 2/3 |
| v004 | 3/3 | 3/3 | 0.884 | 0.891 | 0.1206 | 39.4 | 240 | 4.0 | passed, score 0.8876 |
| v005 | 3/3 | 3/3 | 0.934 | 0.940 | 0.1233 | 21.3 | 153 | 2.3 | passed, score 0.9366 |
| v006 | 3/3 | 2/3 | 0.949 | 0.634 | 0.1298 | 16.0 | 150 | 1.8 | holdout 2/3 |

`*` train evaluation stopped at the first failing seed (fail fast); its score counts the untested seeds as failed, so it is a lower bound.
