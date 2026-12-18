# Seeds used for eucentric_height

- train (development, LLM sees details): [1, 2, 3]
- val (development holdout, LLM sees counts): [51, 52, 53]
- probe (development, scripted probe before the first draft): []
- test (final checks only): [700, 701, 702, 703, 704]
- development and test overlap: **none**

| time | role | seeds | run | version | skill |
|---|---|---|---|---|---|
| 2026-12-17 14:04:00 | train | [1] | 20261217-135942 | v001 | - |
| 2026-12-17 14:08:22 | train | [1] | 20261217-135942 | v002 | - |
| 2026-12-17 14:12:33 | train | [1, 2, 3] | 20261217-135942 | v003 | - |
| 2026-12-17 14:13:37 | val | [51, 52, 53] | 20261217-135942 | v003 | - |
| 2026-12-17 14:15:37 | train | [1, 2, 3] | 20261217-135942 | v004 | - |
| 2026-12-17 14:16:38 | val | [51, 52, 53] | 20261217-135942 | v004 | - |
| 2026-12-17 14:18:26 | train | [1, 2, 3] | 20261217-135942 | v005 | - |
| 2026-12-17 14:19:21 | val | [51, 52, 53] | 20261217-135942 | v005 | - |
| 2026-12-17 14:20:58 | train | [1, 2, 3] | 20261217-135942 | v006 | - |
| 2026-12-17 14:21:47 | val | [51, 52, 53] | 20261217-135942 | v006 | - |
| 2026-12-17 14:24:00 | test | [700, 701, 702, 703, 704] | eval-20261217-142236 | - | skills\eucentric_height.py |
