# tem_autofocus - run 20261217-184921

- LLM: claude-opus-5-5 via Claude Code CLI (subscription login) (effort high); status: **stopped: bench error in the stress stage**
- seeds: {'train': [1, 2, 3], 'val': [51, 52, 53]}; lessons at start: e2bf6b48e791 (general: knowledge/general.md)
- iterations 1, LLM calls 1 (of which lessons update: 0; failed in transit, retried: 0), tokens in 2 / out 12714 / cache read 0 / cache write 7363
- twin time 1.9 min, twin calls 69, wall time 3.7 min, best version v000
- score of the best version (success rate / (1 + mean s / 300)): train -, holdout - (holdout = development estimate of the unseen-seed score; the real check is the organisers' bench on fresh seeds, `pixi run bench`)

| version | train | holdout | train score | holdout score | mean final error | mean s | twin calls | twin min | result / why it failed |
|---|---|---|---|---|---|---|---|---|---|
| v001 | 3/3 | 3/3 | 0.996 | 0.996 | inf | 1.3 | 42 | 0.4 | bench error in the stress stage |

`*` train evaluation stopped at the first failing seed (fail fast); its score counts the untested seeds as failed, so it is a lower bound.
