# Seeds used for center_c2_aperture

- train (development, LLM sees details): [1, 2, 3]
- val (development holdout, LLM sees counts): [51, 52, 53]
- probe (development, scripted probe before the first draft): []
- test (final checks only): [1000, 1001, 1002, 1003, 1004, 1005, 1006, 1007, 1008, 1009]
- development and test overlap: **none**

| time | role | seeds | run | version | skill |
|---|---|---|---|---|---|
| 2026-12-17 00:37:50 | train | [1, 2, 3] | 20261217-003146 | v001 | - |
| 2026-12-17 00:40:21 | val | [51, 52, 53] | 20261217-003146 | v001 | - |
| 2026-12-17 00:43:13 | train | [1, 2, 3] | 20261217-003146 | v002 | - |
| 2026-12-17 00:44:34 | val | [51, 52, 53] | 20261217-003146 | v002 | - |
| 2026-12-17 00:46:59 | train | [1, 2, 3] | 20261217-003146 | v003 | - |
| 2026-12-17 00:47:58 | val | [51, 52, 53] | 20261217-003146 | v003 | - |
| 2026-12-17 00:50:15 | train | [1, 2, 3] | 20261217-003146 | v004 | - |
| 2026-12-17 00:51:17 | val | [51, 52, 53] | 20261217-003146 | v004 | - |
| 2026-12-17 01:02:04 | test | [1000, 1001, 1002, 1003, 1004, 1005, 1006, 1007, 1008, 1009] | eval-20261217-005902 | - | skills\center_c2_aperture.py |
