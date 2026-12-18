# Yuqing's factory runs: what exists and how to fetch it

The logs of every development run stay on Yuqing Huang's own branch, `origin/skill-factory-particles` (commit
`5d82dd6`), under `skill_factory/factory_runs/`. They are about 13 MB and are not copied into this branch. Each
folder holds `log.jsonl` (every LLM call with turns, tokens and cost, every twin run), `summary.json`,
`config.json`, the prompts the LLMs saw and the skill files the run produced. Transcripts, workspaces and attempt
folders were already left out upstream (5.7 GB). Local paths in the logs appear as `<local>/`.

**Read `PROVENANCE.md` before quoting any number from this page.** It records which comparisons are one run per
version rather than a search, which C2 results are void, which cost columns are lower bounds, and which files are
hand edits rather than factory output.

## Fetch

```
git show origin/skill-factory-particles:skill_factory/factory_runs/PROVENANCE.md
git show origin/skill-factory-particles:skill_factory/factory_runs/summary.csv
git show origin/skill-factory-particles:skill_factory/factory_runs/<folder>/summary.json
git ls-tree --name-only origin/skill-factory-particles:skill_factory/factory_runs
```

A whole folder, into a scratch directory outside this repository:

```
git archive origin/skill-factory-particles skill_factory/factory_runs/<folder> | tar -x -C /tmp/yuqing-runs
```

## Factory runs

Columns: status, LLM calls, developer turns, cost (USD, lower bound), dev twin seconds, held-out pass rate, final
pass rate, the summary's own `final_score`. `-` means the field is absent because the run never reached that stage.
`v4` and later report `audit_verdict` from the reviewer. Numbers are each folder's `summary.json`; the `_all`
folders hold one such file per task.

| run folder | task | status | calls | turns | cost | dev twin s | held-out | final | score |
|---|---|---|---|---|---|---|---|---|---|
| `20261215-231606_v0_baseline_tem_autofocus` | tem_autofocus | baseline, no LLM | - | - | - | - | 5/5 (10.3 s) | 5/5 (9.9 s) | - |
| `20261215-231930_v0_tem_autofocus` | tem_autofocus | accepted | 1 | 3 | $0.153 | 1217 | - | 1.0 (11.5 s) | 0.963 |
| `20261215-235212_v0_eucentric_height` | eucentric_height | unfinished: no progress in 3 | 5 | 47 | $1.988 | 105 | - | - | - |
| `20261216-002757_v1_eucentric_height` | eucentric_height | unfinished: no progress in 5 | 15 | 110 | $9.131 | 995 | 0.0 | - | - |
| `20261216-014129_v1_eucentric_height` | eucentric_height | unfinished: no progress in 5 | 10 | 81 | $5.512 | 199 | 0.0 | - | - |
| `20261216-023007_v1_eucentric_height` | eucentric_height | accepted (clean) | 1 | 6 | $0.255 | 1082 | 1.0 | 0.8 (14.8 s) | 0.762 |
| `20261216-025557_v1_eucentric_height` | eucentric_height | accepted (clean) | 1 | 4 | $0.272 | 1231 | 1.0 | 1.0 (22.5 s) | 0.930 |
| `20261216-032103_v1_center_c2_aperture` | center_c2_aperture | unfinished: no progress in 5 | 6 | 84 | $3.871 | 128 | 0.0 | - | - |
| `20261216-040609_v1_center_c2_aperture` | center_c2_aperture | accepted (clean) | 1 | 5 | $0.476 | 1385 | 1.0 | 0.8 (22.9 s) | 0.743 |
| `20261216-044132_v1_center_c2_aperture` | center_c2_aperture | accepted (clean) | 1 | 4 | $0.425 | 1027 | 1.0 | 1.0 (23.0 s) | 0.929 |
| `20261216-051037_v1_find_particles` | find_particles | unfinished: no progress in 5 | 7 | 42 | $2.695 | 183 | 0.0 | - | - |
| `20261216-060451_v1_find_particles` | find_particles | unfinished: no progress in 5 | 11 | 61 | $5.916 | 810 | 0.0 | - | - |
| `20261216-081113_v1_find_particles` | find_particles | no summary (prompts and `log.jsonl` only) | - | - | - | - | - | - | - |
| `20261216-081132_v1_find_particles` | find_particles | no summary (draft + 3 repair prompts) | - | - | - | - | - | - | - |
| `20261216-114016_v1_find_particles` | find_particles | no summary (draft + 1 repair prompt) | - | - | - | - | - | - | - |
| `20261216-120920_v2_all/tem_autofocus` | tem_autofocus | accepted (clean) | 1 | 46 | $1.412 | 1114 | - | 1.0 (8.4 s) | 0.973 |
| `20261216-120920_v2_all/eucentric_height` | eucentric_height | accepted (clean) | 1 | 79 | $1.945 | 608 | - | 1.0 (8.5 s) | 0.972 |
| `20261216-120920_v2_all/center_c2_aperture` | center_c2_aperture | accepted (suspect) | 1 | 76 | $1.996 | 596 | - | 1.0 (4.7 s) | 0.985 |
| `20261216-120920_v2_all/find_particles` | find_particles | accepted (clean), 2 attempts | 2 | 333 | $1.658 ($8.789 after recount) | 3076 | - | 1.0 (48.7 s) | 0.860 |
| `20261216-120920_v2_all/raster_count` | raster_count | accepted (suspect) | 1 | 84 | $2.501 | 1735 | - | 1.0 (19.3 s) | 0.940 |
| `20261216-120920_v2_all/find_particles_BLOCKED_by_usage_limit` | find_particles | stopped by the usage limit | - | - | - | - | - | - | - |
| `20261216-165147_v3_all/tem_autofocus` | tem_autofocus | accepted (clean) | 1 | 24 | $0.676 | 747 | - | 1.0 (7.1 s) | 0.977 |
| `20261216-165147_v3_all/eucentric_height` | eucentric_height | accepted (clean) | 1 | 116 | $4.110 | 1426 | - | 1.0 (11.8 s) | 0.962 |
| `20261216-165147_v3_all/center_c2_aperture` | center_c2_aperture | accepted (suspect) | 1 | 67 | $1.776 | 402 | - | 1.0 (3.6 s) | 0.988 |
| `20261216-165147_v3_all/find_particles` | find_particles | accepted (clean) | 1 (2 counted) | 314 | $5.282 ($5.55 after recount) | 2042 | - | 1.0 (44.0 s) | 0.872 |
| `20261216-165147_v3_all/raster_count` | raster_count | accepted (clean) | 1 | 157 | $5.562 | 1156 | - | 1.0 (8.0 s) | 0.974 |
| `20261217-045338_v4_all/tem_autofocus` | tem_autofocus | accepted (clean) | 1 | 164 | $7.030 | 2059 | 1.0 | 1.0 (11.1 s) | 0.964 |
| `20261217-045338_v4_all/eucentric_height` | eucentric_height | accepted (clean) | 1 | 33 | $1.571 | 241 | 1.0 | 0.8 (4.4 s) | 0.788 |
| `20261217-045338_v4_all/center_c2_aperture` | center_c2_aperture | unfinished: no progress in 3 (cheat) | 6 | 310 | $13.352 | 1689 | 0.0 | - | - |
| `20261217-045338_v4_all/raster_count` | raster_count | accepted (clean) | 1 | 129 | $5.818 | 614 | 1.0 | 1.0 (5.7 s) | 0.981 |
| `20261217-045338_v4_all/find_particles` | find_particles | accepted (clean) | 1 | 188 | $5.705 | 1446 | 1.0 | 1.0 (29.0 s) | 0.912 |
| `20261217-091733_v4_center_c2_aperture` | center_c2_aperture | accepted (clean) | 1 | 50 | $1.517 | 328 | 1.0 | 1.0 (8.1 s) | 0.974 |
| `20261217-102347_v4.1_find_particles` | find_particles | accepted (clean) | 1 | 253 | $3.724 (cut off at 1 h; transcript gives >= $6.06) | 1747 | 1.0 | 1.0 (42.2 s) | 0.877 |
| `20261217-113658_v4.1_raster_count` | raster_count | accepted (clean) | 1 | 175 | $6.589 | 885 | 0.8 | 1.0 (10.9 s) | 0.965 |

The v4 C2 loss was a missing input, not a factory bug: the operator had approved the stored beam-walk calibration,
no task text said so, and the reviewer called it "cheat". The rerun with the approval field
(`20261217-091733_v4_center_c2_aperture`) was accepted on attempt 1.

The v5 run (started 2026-12-17 13:10, interrupted at 13:24 and resumed with `--resume` at 13:27 on a new twin) was
still running when the branch was cut, so there is no `*_v5_*` folder.

## Scoring folders (the organisers' bench, not factory runs)

Each holds the skill files that were scored and the bench's own `result.json`; several also hold
`bench_report.json` or a rescoring script. No `summary.json`, so no LLM or twin columns.

| folder | what is in it | score |
|---|---|---|
| `organisers_bench_300-304` | `v1`, `v2`, `v2_untuned`, `v3`, `v3_untuned` skill sets, seeds 300-304 | 0.380 / 0.574 / 0.758 / 0.461 / 0.407 (PROVENANCE) |
| `organisers_bench_305-314_pick` | the per-task mix, seeds 305-314 | 0.698 |
| `organisers_bench_305-314_rescored` | `bench_wrap.py`, `pick`, `v2_untuned`, seeds 305-314 | pick 0.716, v2_untuned 0.740 |
| `organisers_bench_320-329` | `v2_untuned`, `v4`, seeds 320-329, old rules | 0.641 / 0.623 |
| `organisers_bench_new_rules_320-329` | `v2`, `v4`, `v4_1`, seeds 320-329, new rules | 0.751 / 0.768 / 0.580 |
| `find_particles_key_check` | scripts that compare her finds with the organisers' key on the real seed-305 image | - |
| `fallback_v4_c2a06` | the v4 C2 attempt 06 the factory never accepted (`set/`) | - |
| `skills_v1_replaced_2026-12-17` | the three v1 skills `skills/` held before 17 December | 0.187 |
| `skills_v2_replaced_2026-12-17` | the v2 untuned set that replaced them | 0.740 |
| `summary.csv` | one row per run, v0 to v3 (the v4 and v4.1 runs are not in it) | - |

The `skills/` in this branch is the set delivered after those replacements. Its `result.json` is the organisers'
bench on seeds 800-809: **score 0.965**, every task 5/5 (autofocus 0.959 at 12.8 s, eucentric 0.982 at 5.5 s, C2
0.976 at 7.5 s, find_particles 0.925 at 24.4 s, raster_count 0.982 at 5.6 s).
