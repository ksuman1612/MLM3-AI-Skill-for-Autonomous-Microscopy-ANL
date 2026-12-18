# eucentric_height - run 20261217-135942

- LLM: claude-opus-5-5 via Anthropic API (https://api.anthropic.com, own key) (effort high); status: **success (score stopped improving)**
- seeds: {'train': [1, 2, 3], 'val': [51, 52, 53]}; lessons at start: de3ac4604d97 (general: knowledge/general.md)
- iterations 6, LLM calls 7 (of which lessons update: 1; failed in transit, retried: 0), tokens in 54302 / out 85927 / cache read 22430 / cache write 8972
- twin time 8.5 min, twin calls 414, wall time 22.6 min, best version v005
- score of the best version (success rate / (1 + mean s / 300)): train 0.987, holdout 0.986 (holdout = development estimate of the unseen-seed score; the real check is `python -m factory eval`)

| version | train | holdout | train score | holdout score | mean final error | mean s | twin calls | twin min | result / why it failed |
|---|---|---|---|---|---|---|---|---|---|
| v001 | 0/3* | - | 0.000* | - | 14.8 | 50.9 | 43 | 1.1 | seed 1: RuntimeError: no usable correlation after relocations |
| v002 | 0/3* | - | 0.000* | - | 21.63 | 34.5 | 33 | 1.0 | seed 1: {"start_um": 14.798747162218206, "end_um": 21.626793302641396} |
| v003 | 3/3 | 3/3 | 0.974 | 0.974 | 0.1439 | 8.1 | 122 | 1.8 | passed, score 0.9737 |
| v004 | 3/3 | 3/3 | 0.981 | 0.981 | 0.02996 | 5.9 | 102 | 1.7 | passed, score 0.9807 |
| v005 | 3/3 | 3/3 | 0.987 | 0.986 | 0.03038 | 3.9 | 60 | 1.5 | passed, score 0.9865 |
| v006 | 3/3 | 3/3 | 0.985 | 0.987 | 0.03441 | 4.5 | 54 | 1.3 | passed, score 0.9862 |

`*` train evaluation stopped at the first failing seed (fail fast); its score counts the untested seeds as failed, so it is a lower bound.
