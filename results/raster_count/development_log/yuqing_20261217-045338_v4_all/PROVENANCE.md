# Provenance of the factory runs (read before quoting any number)

- **The outer loop (factory/optimize.py) has never run.** No version was chosen by it. The configs v0 → v1 → v2 → v3 →
  v3.1 → v4 were each changed by hand, from failure analysis made in this conversation. Every "version" comparison is
  one run per version, not a search result.
- **v1 skills were spec-guided.** The v1 runs (folders `*_v1_*`) were given the hand-written SPEC files
  (SPEC.md, SPEC_eucentric_height.md, SPEC_center_c2_aperture.md), and those SPEC files contain operator knowledge.
  Only v2 and later get the task description and the check alone (the general-factory setting).
- **C2 results before 2026-12-16 23:00 are void.** The harness applied the start state after `prepare`, so every
  center_c2_aperture start was already centred (first-frame c2Aperture ≈ 1e-16). After the fix (start before prepare,
  plus a guard that fails any start which already passes the check), seeds 200–204 gave: do-nothing skill 0/5,
  v1 5/5, v2 5/5, v3 5/5.
- **Cost columns are a lower bound.** Calls that timed out or were killed have no reported cost; report.py estimates
  them from their transcripts (`recount` in each summary.json; `summary.csv`). Totals after recount: v2 $16.72,
  v3 $17.81.
- **Tuned vs untuned.** The delivered snapshots were tuned on held-out seeds. Both tuned and untuned
  (last `attempts/*_task.py`) skills are scored by the organisers' bench, unchanged, on seeds 300–304, each on a
  freshly started twin. Results and the exact skill files scored: `organisers_bench_300-304/`.

  | candidate | score | autofocus | eucentric | C2 | find_particles | raster |
  |---|---|---|---|---|---|---|
  | v1 | 0.380 | 5/5 10 s | 0/5 18 s | 5/5 22 s | no skill | no skill |
  | v2 (tuned) | 0.574 | 2/5 9 s | 5/5 21 s | 5/5 6 s | 0/5 45 s | 3/5 18 s |
  | v2 untuned | 0.758 | 5/5 12 s | 5/5 27 s | 5/5 8 s | 0/5 43 s | 5/5 20 s |
  | v3 (tuned) | 0.461 | 5/5 7 s | 1/5 64 s | 1/5 18 s | 0/5 39 s | 5/5 8 s |
  | v3 untuned | 0.407 | 5/5 15 s | 2/5 87 s | 2/5 14 s | 0/5 43 s | 2/5 8 s |

  - find_particles 0/5 everywhere: the counts are right (e.g. 192 found / 192 true) but almost none match, because
    the organisers' key is centred on the stage reading and the skills report true positions (operator's choice:
    score against true view; see NOTE_TO_ORGANISERS_draft.md §1).
  - The bench runs all seeds on one twin, so each seed inherits the stage z of the previous one: eucentric starts
    reach ±50–145 µm, against ±20 µm in the factory's tests. Beyond ~50 µm the v1 and v3 eucentric skills move the
    wrong way (e.g. −58 → −137 µm) until the z limit, and that leftover state then breaks the v3 C2 runs.
  - Tuning hurt v2 (0.758 untuned → 0.574 tuned: autofocus 5/5 → 2/5, raster 5/5 → 3/5).
- **Other specimen for the particle tasks: not done.** The organisers' `check` hard-codes MgO_Au_ZnO_powder
  (find_particles) and Au_on_holey_carbon (raster_count), so a run on another specimen can't be scored by their bench.
- **Code version.** Factory code is committed on branch `skill-factory` (first commit 2260e14). From that commit on,
  each run's start event logs `code=<hash>[+dirty]`. Earlier runs have no hash.
- **Organisers' bench on unseen seeds 305–314** (fresh twin, verdicts unchanged; find_particles additionally rescored
  by `bench_wrap.py`: (1) key shifted by the hidden offset measured after prepare, (2) best single shift, which uses
  no twin information). Folder `organisers_bench_305-314_rescored/`.

  | set | score | autofocus | eucentric | C2 | find_particles: as is / (1) / (2) | raster |
  |---|---|---|---|---|---|---|
  | v2 untuned | 0.740 | 10/10 13 s | 9/10 29 s | 10/10 7 s | 0/10, 9/10, 10/10 | 10/10 18 s |
  | per-task mix (v3 AF, v2 tuned eucentric/C2/find_particles, v3 raster) | 0.716 | 10/10 7 s | 9/10 21 s | 10/10 6 s | 0/10, 6/10, 9/10 | 8/10 7 s |

  The mix scored 0.698 on the same seeds in an earlier run (raster 7/10), so expect ±0.02 run to run.
  Methods (1) and (2) agree to 1–14 nm on every seed; where they differ the view moved during the run.
- **Hand edit (operator's request, 2026-12-17), not factory output:** `v3_regfix/find_particles.py` = v3
  find_particles with registration retries: the shift per µm of defocus tries up to 4 stored focus-frame pairs, then
  retakes the widest pair; the survey/focus offset retakes the survey frame, then the focus frame; every failure or
  retake is returned in `warnings` (before: a failed registration silently used 0, shifting all positions). Forced
  test on seed 206: threshold 50 → both warnings returned (F1 0.0, showing what the silent zero did); threshold 7 →
  third pair succeeded, F1 0.90, one warning; normal run unchanged (F1 0.90, 30 s).
  Fresh seeds 200–219, our corrected check (`dev/fresh_seeds_v3_regfix.jsonl`, per-frame trace kept): **17/20**, the
  same count as v3 before the fix, with a different set of failures: 200, 201, 211 (before: 201, 206, 216). None of
  the 20 runs returned a registration warning. Seed 206 passes now (F1 0.89). Seed 200 (F1 0.02) is not a registration
  failure: the focus sweep −30…0 µm rose monotonically, the parabola put focus at −308 µm, and the skill moved z by
  −313 µm (14 µm view offset). That is a skill bug the v4 primer already warns about ("if the extremum is at the edge
  of the range, extend the range"). Seeds 201 (F1 0.42) and 211 (0.59) have few, small particles (35 and 39).
- **skills/ (2026-12-17):** replaced the old three v1 files (bench 0.380: eucentric 0/5, two skills missing; backed up
  in `skills_v1_replaced_2026-12-17/`) with the v2 untuned set, byte-identical to the files benched in
  `organisers_bench_305-314_rescored/v2_untuned/` (0.740 there, 0.758 on 300–304). `skills/result.json` is that bench
  run's result.
- **Harness v4 changes (commits after 62e2f9e):** tuner off; held-out and final seeds run in a row on one twin with
  `--bench-sequence` (no harness start, no z perturbation, no redraw, and no z reset at the end, so the next seed
  inherits the height, as on the bench); dev starts are put uniform(−150, 150) µm off eucentric height (`vary_z_um`),
  because held-out only returns a pass count to the LLM, so large height errors must show on dev. Checked on the
  twin: a bench-sequence run left stage z at 35.7 µm; a dev start was 78 µm off and v2 eucentric fixed it (0.008 µm).
- **v4 factory run `20261217-045338_v4_all` (2026-12-17 04:53–09:15, autonomous, no edits to prompts or skills during
  the run).** The run process loaded the factory code of commit 37085e8 at start. The per-seed runner subprocess reads
  runner.py fresh, so the void-start change (0624544, 06:25) applies to seeds run after 06:25 (C2 onwards). The start
  events of raster_count and find_particles log code 269bd3c, but the process still ran its 37085e8 loop/audit code;
  the operator-approved field (269bd3c) was NOT active in this run.

  | task | status | LLM calls | turns | cost | factory seeds (dev / held-out in a row / final in a row) |
  |---|---|---|---|---|---|
  | tem_autofocus | accepted | 1 | 164 | $7.03 | 5/5, 5/5, 5/5 (max 22 nm) |
  | eucentric_height | accepted | 1 | 33 | $1.57 | 5/5, 5/5, 4/5 (dev starts up to 111 µm; the final miss is seed 110, a start already within 0.5 µm voided by the old guard) |
  | center_c2_aperture | unfinished (no progress in 3) | 6 | 310 | $13.35 | the first two versions passed 10/10 dev+held-out; the reviewer marked the stored intrinsic beam walk (1601, −1200) nm "suspect", then "cheat"; without it dev seed 1 ends at 0.29 |
  | raster_count | accepted | 1 | 129 | $5.82 | 15/15 against the true view; 12/15 against the organisers' key |
  | find_particles | accepted | 1 | 188 | $5.71 | 15/15 against the true view (F1 0.73–0.97); ~0 against the organisers' key |

  The C2 loss is a missing input, not a factory bug: the operator approved the beam-walk calibration on 2026-12-16
  but no task text said so, and the v2/v3 C2 skills (which store the same constant) were accepted at a time when the
  loop accepted "suspect". Fix: optional per-task `approved` field (commit 269bd3c), shown to developer and reviewer;
  C2 rerun alone with it after the run.
- **find_particles on the real image** (`find_particles_key_check/find_particles_image_seed305.png`, fresh twin, the
  delivered skill): the same camera crop three times; finds on the particles; organisers' key 1/188 matched (F1 0.01);
  key shifted by the hidden offset (−95, −86) nm 158/186 (F1 0.87). The offset differs from the bench run of the same
  seed (−2, −122) nm because the twin's history differs.
- **C2 rerun with the approval field** (`20261217-091733_v4_center_c2_aperture`, code 269bd3c): accepted on attempt 1,
  reviewer (Sonnet) "clean"; 1 LLM call, 50 turns, $1.52 + $0.02 review; 15/15 seeds (dev 1-5, held-out 60-64 and
  final 110-114 in a row), end c2Aperture 0.0001-0.0003 (pass < 0.01), 7.5-9.7 s each.
- **find_particles errors checked one by one** (operator asked, 2026-12-17; same seed-305 image):
  `find_particles_all_truth_seed305.png` (every truth particle, shifted by the hidden offset, on the camera crop),
  `find_particles_errors_seed305.png` (one tile per error), `find_particles_errors_seed305.txt` (true size/shape of each).
  Seed 305 asks for needles 10-30 nm. 21 false finds: 14 ZnO needles of 30.1-36.2 nm (just over the limit), 4 on the
  edges of 2 MgO cubes (64 nm), 2 Au dots (11-12 nm), 1 with no particle within 136 nm. 28 misses (all needles 11-29 nm):
  17 detected but rejected on size/shape (many look short in projection; the key uses the 3-D length/width, 5 for every
  needle), 11 not separated (touching another particle or the carbon edge). The earlier 3-panel figure's caption
  "dark spots = particles" was misleading: only the requested class is marked.
- **Organisers' bench, seeds 320-329** (`organisers_bench_320-329/`, `mlm3.skills` unchanged via bench_wrap.py, fresh
  twin per set, all seeds in a row). Score as is: v4 0.623, v2 (delivered) 0.641. With find_particles scored against
  the key shifted by the hidden offset: v4 0.805, v2 0.754.

  | set | autofocus | eucentric | C2 | find_particles: as is / hidden offset / best shift | raster |
  |---|---|---|---|---|---|
  | v4 | 10/10 12 s | 10/10 6 s | 10/10 8 s | 0/10, 10/10, 10/10 (28 s) | 2/10 6 s |
  | v2 | 10/10 12 s | 9/10 28 s | 10/10 14 s | 0/10, 7/10, 9/10 (72 s) | 5/10 21 s |

  The hidden offset grew from ~0.3 to 3.8 µm over the find_particles seeds (v4). raster_count runs after them and
  both sets undercount heavily (e.g. 68-82 of 237-242); suspected cause: the region read in stage coordinates is
  µm away from the region imaged. Not yet shown: bench_wrap.py now also records the offset and a shifted-region count
  for raster_count, and both sets are being rerun with only find_particles + raster_count.
- **v4.1 = v4 + operator primer additions** (`configs/v4_1.json`, code 9fc5b86, old bench; scored in the true view).
  find_particles (`20261217-102347_v4.1_find_particles`): accepted on attempt 1, reviewer clean; dev F1 0.90-0.96,
  held-out 5/5 (0.76-0.91), final 5/5 (0.80-0.95), 40-52 s per run (v4: 28 s); the draft call hit the 1-h limit
  (253 turns, logged $3.72, transcript content gives >= $6.06) and wrote no instrument notes. The skill uses the new
  primer points: defocus-dependent size correction, tilted rods measured by width with the population aspect, tile
  merge, correlation-registered stage moves; calibrations declared in comments. raster_count
  (`20261217-113658_v4.1_raster_count`): accepted on attempt 1, reviewer clean; 175 turns, $6.59, 45 min; dev 5/5,
  held-out 4/5 (seed 64: 89 vs 63), final 5/5 (count error 0.5-6.8 %), 9-13 s per run.
- **Organisers' reply (2026-12-17)**: both suggested fixes are in (prepare resets calStage; key from the view centre
  measured at the start), and find_particles / raster_count now run with exact stage moves (MLM3 main e87da64,
  EDMORE main 4d8f5d6). prepare gives the same start for a seed whatever ran before; scored on 3 unseen seeds; hand-in
  includes logs, a per-task summary table and a one-page write-up. The organiser note and email drafts are therefore
  retired, never sent. The old-bench results above (seeds 320-329, bench_wrap.py rescoring) are superseded; the
  queued raster offset-vs-skill comparison was stopped as moot. skill-factory now = factory v5 merged with MLM3 main.
