# center_c2_aperture - run 20261217-175536

- LLM: claude-opus-5-5 via stub (no API call) (effort high); status: **success (score stopped improving)**
- seeds: {'train': [1, 2, 3], 'val': [51, 52, 53]}; lessons at start: a915eb3a61c8 (general: built-in (factory/modes/stateless/base_knowledge/general.md))
- iterations 2, LLM calls 3 (of which lessons update: 1; failed in transit, retried: 0), tokens in 0 / out 0 / cache read 0 / cache write 0
- twin time 0.3 min, twin calls 78, wall time 0.3 min, best version v001
- score of the best version (success rate / (1 + mean s / 300)): train 0.996, holdout 0.996 (holdout = development estimate of the unseen-seed score; the real check is `python -m factory eval`)

| version | train | holdout | train score | holdout score | mean final error | mean s | twin calls | twin min | result / why it failed |
|---|---|---|---|---|---|---|---|---|---|
| v001 | 3/3 | 3/3 | 0.996 | 0.996 | 0.001086 | 1.3 | 78 | 0.3 | passed, score 0.9957 |
| v002 | static_fail | - | - | - | - | - | - | - | factory/checker.py: line 6: getattr is not allowed |

`*` train evaluation stopped at the first failing seed (fail fast); its score counts the untested seeds as failed, so it is a lower bound.
