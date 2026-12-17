# Final check of the hand-in set, 17 December 2026 evening

`python -m evaluation.official_check skills`, a fresh twin per run on port 7551, all five tasks in the official order, each run
once and never tuned on. The worktree's own code was used (`factory.__file__` printed from the worktree before the runs). Both
result files and the full stdout are in this folder.

| Task | Whose file | 100-104 | 110-114 |
|---|---|---|---|
| tem_autofocus | Suman's (`getattr` edit) | 5/5, 0.74 s, 0.9975 | 5/5, 0.72 s, 0.9976 |
| eucentric_height | Suman's | 5/5, 1.70 s, 0.9944 | 5/5, 1.80 s, 0.9940 |
| center_c2_aperture | Suman's | 5/5, 1.34 s, 0.9956 | 5/5, 1.50 s, 0.9950 |
| find_particles | Yuqing's (made self-contained) | 5/5, 27.04 s, 0.9173 | 5/5, 20.00 s, 0.9375 |
| raster_count | Yuqing's | 5/5, 7.18 s, 0.9766 | 5/5, 6.56 s, 0.9786 |
| **Total** | | **25/25, 0.9763** | **25/25, 0.9806** |

Both clear the 0.973 of the previous set, so nothing was put back. Every start passed in both runs.

The times are upper bounds. Several twins were alive on this Mac during the evening. `find_particles` took 27.0 s per start on
100-104 and 20.0 s on 110-114 with the same file, which is the size of the noise on that task.

## A faster set exists, and it is a decision for Joseph

Another session built two candidate sets at `/Users/frimpsjoe/Documents/05_Code/skill-factory/speed_17dec/` (outside the repo).
Their numbers, read from their own result files, which are copied into `../alt_sets_speed17dec/`:

| Set | 100-104 | 110-114 |
|---|---|---|
| set_fastest (`maxset_100.json`, `maxset_110.json`) | 25/25, 0.9849 | 25/25, 0.9856 |
| set_robust (`robust_100.json`, `robust_110.json`) | 25/25, 0.9797 | 25/25, 0.9792 |
| this hand-in | 25/25, 0.9763 | 25/25, 0.9806 |

Their C2 and eucentric files are byte-identical to the ones handed in here, and their `set_fastest` autofocus is Suman's file
*without* the `getattr` edit, so it fails `factory/checker.py`. The whole gap is `find_particles` and `raster_count`, and both of
those files were changed by hand after Yuqing's factory (their README says so). The changes are real tuning, not plumbing:
`find_particles` `mag_nominal` 20000 -> 17500 and `tile_step_um` 2.0 -> 3.0, `raster_count` `hop_um` 1.3 -> 2.0 and `stage_gain0`
0.8 -> 1.0. So Yuqing's 10/10 on the neutral starts 900-909 does not carry over to them, and their folder records no development
seed set, only numbers on 100-114, which the rules forbid tuning on. That is why this lane handed in the files that have neutral-seed
evidence instead. Taking their speed is Joseph's call, not this lane's.
