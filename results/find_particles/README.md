# Find particles: how we got there

Goal: list the positions of all particles of a given size and shape in a 6 x 6 um box (F1 of at least 0.6). 9 Claude calls in two factory runs, then work by hand.

| Step | Result | What was learned or went wrong | What changed |
|---|---|---|---|
| Run 1: e01-e03, experiments | data | - | - |
| Run 1: v04, v05, v06 | 0/5 each | particles were found, but at wrong positions: the stage covers only about 84 % of each move and does not report it | several detectors and focus methods |
| By hand on the twin | settings | 8300x, C2 0.70, 16 um under focus: one picture shows about 97 % of the particles | start settings given to the factory |
| Run 2: v01 | 2/5 | angle 0.22 degrees and scale 0.13 % off; drift during 10 pictures | - |
| Run 2: v02 | validation 8/15 | a needless focus series let the view drift; needles were cut into beads | 2 pictures instead of 10, corrected angle and scale |
| Run 2: v03 | exam 18/20 **with the stage error removed, so not an official score** | the true position is still unknown in the real test | needles kept whole, drift measured |
| By hand: copper landmark, draft v2 | official check: known starts 5/6, unseen starts 2/6 ([log](landmark_v2_official_check_12_starts.txt)) | three unseen starts ended 170 to 1050 nm off, so a wrong position was accepted. The corner of the copper grid window gives the true position when it is read correctly | walk to the corner, measure, follow the particles back |
| By hand: drafts v3, v4 | v3: 6/12; v4: traced only | after a change of tilt direction the twin ignores small tilts, so old pictures of the copper stayed mixed in | the last matching step is limited; every tilt is read back |
| By hand: **draft v5** | official check: starts seen before 4/6, new starts 7/8 ([log](landmark_v5_official_check_14_starts.txt)) | the three failures are 17 to 38 nm off, too much for very small particles | 6 pictures must agree; weak matches are checked again |

Pictures, data and scripts of the landmark work: `evaluation/find_particles_landmark/`. Tricks and dropped ideas: `NOTES.md`.

## Hand-in file (17 Dec, evening)

`skills/find_particles.py` is **Yuqing's**, from her factory on branch `skill-factory-particles`, commit `5d82dd6`,
path `skill_factory/skills/find_particles.py`, made self-contained by hand. The file she was scored on has sha256
`33ab3bb040a2...` (`../official_17dec/neutral_900-909/sha_identity.txt`); the file here is that one plus the hand edit below.

Neutral seeds 900-909:

| File | Passed | Mean time | Score | Raw file |
|---|---|---|---|---|
| Yuqing's (now the hand-in) | 10/10 | 19.82 s | 0.9380 | [`neutral_900-909/yuqing/existing3/result_900-909.json`](../official_17dec/neutral_900-909/yuqing/existing3/result_900-909.json) |
| Ours (previous hand-in) | 9/10 | 11.84 s | 0.8658 | [`neutral_900-909/joseph/existing3/result_900-909.json`](../official_17dec/neutral_900-909/joseph/existing3/result_900-909.json) |

Her lowest F1 on those ten starts is 0.795 (seed 906, 50 particles), against a limit of 0.60. Ours failed that same start at F1
0.582 and sat between 0.65 and 0.90 on the rest, so its margin was thin everywhere. She is 8 s slower per start, which costs 0.026
of score; the one failure costs 0.097. Per-seed lines:
[`yuqing/existing3/stdout_900-909.txt`](../official_17dec/neutral_900-909/yuqing/existing3/stdout_900-909.txt) and
[`joseph/existing3/stdout_900-909.txt`](../official_17dec/neutral_900-909/joseph/existing3/stdout_900-909.txt).

### Hand edit, line by line

Her file failed `factory/checker.py` with `line 16: import of importlib.util`, `line 17: import of pathlib` and
`line 256: __file__ is not allowed`: at run time it loaded its sibling `raster_count.py` from disk, which breaks the
one-self-contained-file rule. Full diff: [`equivalence_single_file/hand_edit.diff`](equivalence_single_file/hand_edit.diff), produced
by [`equivalence_single_file/build_single_file.py`](equivalence_single_file/build_single_file.py) (the script's paths point at the
scratch copies it was run from; it is kept as the record of the four edits, not as a build step).

- Lines 16-17, `import importlib.util` and `import pathlib`, deleted.
- Lines 255-257, the three-line `_sibling(name)` helper that did the file load, deleted.
- Line 459, `RC = _sibling("raster_count")`, became `RC = _raster_count()`.
- Appended after the end of the file: her whole `raster_count.py`, copied verbatim from the same commit and indented into a function
  `_raster_count()` that ends by returning a small namespace object carrying the twelve helpers `find_particles` calls (`SKILL`,
  `acquire`, `analyse_register`, `analyse_small_shift`, `exposure_for`, `img_to_spec`, `measure_defocus`, `measure_view_shift`,
  `set_magnification`, `setup_light`, `z_correct`, `_bin_to`). A function body was used rather than module level because six
  top-level names collide between her two files (`SKILL`, `run`, `img_to_spec`, `spec_to_img`, `navigate`, `plan_tiles`); inside a
  function the copied helpers still resolve each other by closure exactly as they did as a module.

Nothing else changed.

### Proof that the edit changes nothing

Static. [`equivalence_single_file/ast_equivalence.txt`](equivalence_single_file/ast_equivalence.txt), from
[`ast_equivalence.py`](equivalence_single_file/ast_equivalence.py): all 20 functions of `raster_count.py` have an identical syntax
tree in the copy, 17 of her 18 `find_particles` functions are identical, `run` differs only in the one replaced line, and the
`SKILL` dictionary is unchanged.

Runtime. `factory.evaluate` on her own dev seeds 1-5, fresh twin per file, ports 7553 and 7554, each file once
([`equivalence_single_file/comparison.txt`](equivalence_single_file/comparison.txt)).

| | Passed | Mean time | Score | Raw file |
|---|---|---|---|---|
| Her two-file original | 5/5 | 22.20 s | 0.9311 | [`dev_seeds1-5_yuqing_two_file.json`](equivalence_single_file/dev_seeds1-5_yuqing_two_file.json) |
| This one file | 5/5 | 22.34 s | 0.9307 | [`dev_seeds1-5_single_file.json`](equivalence_single_file/dev_seeds1-5_single_file.json) |

Same pass or fail on every seed. Per-seed F1 agrees to between 0.001 and 0.010 (0.875 against 0.886, 0.966 against 0.967, 0.863
against 0.873, 0.898 against 0.901, 0.959 against 0.959), the single-file version being the higher one on all five. The returned
positions agree to about 1 nm, with a handful of detections near the threshold appearing in one run and not the other. That is the
same twin shot noise the autofocus pair showed, not a code difference: the trees are identical. The two runs shared one Mac, so both
times are upper bounds.

Our previous hand-in is kept at `previous_handin/find_particles.py`.
