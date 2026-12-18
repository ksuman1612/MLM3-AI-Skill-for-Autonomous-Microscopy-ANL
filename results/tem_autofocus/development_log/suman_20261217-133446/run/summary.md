# tem_autofocus - run 20261217-133446

- LLM: claude-opus-5-5 via Anthropic API (https://api.anthropic.com, own key) (effort high); status: **success (score stopped improving)**
- seeds: {'train': [1, 2, 3], 'val': [51, 52, 53]}; lessons at start: dd269cb45c20 (general: knowledge/general.md)
- iterations 5, LLM calls 6 (of which lessons update: 1; failed in transit, retried: 0), tokens in 53159 / out 85030 / cache read 16332 / cache write 8166
- twin time 9.0 min, twin calls 340, wall time 22.8 min, best version v005
- score of the best version (success rate / (1 + mean s / 300)): train 0.990, holdout 0.990 (holdout = development estimate of the unseen-seed score; the real check is `python -m factory eval`)

| version | train | holdout | train score | holdout score | mean final error | mean s | twin calls | twin min | result / why it failed |
|---|---|---|---|---|---|---|---|---|---|
| v001 | 2/3 | - | 0.628 | - | 601.9 | 18.4 | 70 | 1.5 | seed 3: {"defocus_nm": -1801.8470144639707} |
| v002 | 3/3 | 3/3 | 0.957 | 0.959 | 2.55 | 13.5 | 120 | 2.6 | passed, score 0.9582 |
| v003 | 3/3 | 3/3 | 0.980 | 0.981 | 2.275 | 6.0 | 66 | 1.8 | passed, score 0.9807 |
| v004 | 3/3 | 3/3 | 0.989 | 0.989 | 3.273 | 3.4 | 48 | 1.5 | passed, score 0.9888 |
| v005 | 3/3 | 3/3 | 0.990 | 0.990 | 2.33 | 3.1 | 36 | 1.6 | passed, score 0.9901 |

`*` train evaluation stopped at the first failing seed (fail fast); its score counts the untested seeds as failed, so it is a lower bound.
