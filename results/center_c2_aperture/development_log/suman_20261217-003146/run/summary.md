# center_c2_aperture - run 20261217-003146

- LLM: claude-opus-5-5 via Anthropic API (https://api.anthropic.com, own key) (effort high); status: **success (score stopped improving)**
- seeds: {'train': [1, 2, 3], 'val': [51, 52, 53]}; lessons at start: a915eb3a61c8 (general: built-in (factory/base_knowledge/general.md))
- iterations 4, LLM calls 5 (of which lessons update: 1; failed in transit, retried: 0), tokens in 41769 / out 56680 / cache read 13284 / cache write 8856
- twin time 10.6 min, twin calls 512, wall time 20.0 min, best version v003
- score of the best version (success rate / (1 + mean s / 300)): train 0.979, holdout 0.976 (holdout = development estimate of the unseen-seed score; the real check is `python -m factory eval`)

| version | train | holdout | train score | holdout score | mean final error | mean s | twin calls | twin min | result / why it failed |
|---|---|---|---|---|---|---|---|---|---|
| v001 | 3/3 | 3/3 | 0.877 | 0.892 | 0.0008529 | 42.1 | 254 | 4.9 | passed, score 0.8842 |
| v002 | 3/3 | 3/3 | 0.955 | 0.954 | 0.001273 | 14.3 | 120 | 2.4 | passed, score 0.9542 |
| v003 | 3/3 | 3/3 | 0.979 | 0.976 | 0.001172 | 6.5 | 78 | 1.6 | passed, score 0.9772 |
| v004 | 3/3 | 3/3 | 0.978 | 0.975 | 0.001243 | 6.6 | 60 | 1.7 | passed, score 0.9769 |

`*` train evaluation stopped at the first failing seed (fail fast); its score counts the untested seeds as failed, so it is a lower bound.
