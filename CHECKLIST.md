# Hand-in checklist, challenge 3.13

**Deadline: Thursday 17 December 2026, 10:59 PM Chicago (11:59 PM EST).** Aim to hand in by 9 PM. Last updated 7:00 PM Chicago.

## 1 Must have
- [x] Five skills, one file each, in `skills/`; all pass the rule checker
- [x] Official scorer with the final rules: 50/50 on 10 starts, total 0.974 (with Suman's C2 skill)
- [x] Factory code, prompts, model name and version
- [x] Logs of our own development runs in `results/`
- [ ] **One-page write-up**: how the factory works, what it found hard, what the numbers show
- [ ] **Video, about 2 minutes** — note: challenge 3.13's own hand-in list
      (`external/MLM3_Challenges/skill_factory/README.md`, "What to hand in") does **not** ask for a video, and the organizers'
      top-level README does not mention one either. It asks for the skills, the factory code and prompts with the model name, the
      development logs with a summary table per task, and the one-page write-up. If the video comes from the hackathon's general
      rules, keep it; otherwise it is optional and the time is better spent on the write-up
- [x] Summary table `results/SUMMARY.md`: calls, tokens, cost, twin time, success for all five
- [ ] Find out where and how to hand in, and who presses the button. Checked on 17 Dec: neither the challenge README nor the
      top-level README names a place, a channel or a deadline for the submission itself, only what to hand in. Ask the organizers
- [x] Commit and push to `skill-factory`
- [x] Merge everyone's work into one branch: `main` now carries the merged factory (pushed 17 Dec, 18:35 EST, no history lost; the
      previous set is the tag `handin-fallback`)
- [ ] Check that the jury can open the repository
- [ ] Hand in

## 2 The team decides
- [x] Every candidate skill was scored with the organizers' scorer on neutral seeds 900-909, which no factory had seen
      (`results/factory_comparison/raw`, `results/official_17dec/neutral_900-909`). Picks follow that test, per task, not per person
- [x] One factory: `factory/` is the frame (strict checker, seed split, task files); the other loops come in as modes and folders,
      and the write-up says plainly that three loops exist and how they compare
- [ ] Who does the video and presses the hand-in button

## 3 Should do
- [x] Hand-in skill set chosen per task from the neutral test (900-909) and run once on the official starts: 25/25 at
      0.976 (100-104) and 25/25 at 0.981 (110-114), `results/official_17dec/final/`. find_particles is now Yuqing's (lowest F1 0.80 on
      900-909), so the seed-906 failure of the old one no longer applies. Previous files in `results/<task>/previous_handin/`
- [ ] Decide (Joseph): keep this set, or swap in the faster hand-tuned particle files from `speed_17dec` (+0.008 total, but tuned
      without dev-seed evidence; lane H2 did not adopt them)
- [x] Development log of every hand-in skill: `results/<task>/development_log/README.md` (Suman's and Yuqing's runs, matched to
      the delivered bytes). Two files have no run log of their own because of the hand edits (autofocus `getattr`, find particles
      made single-file); both edits have equivalence evidence
- [x] Live build of all five tasks with the merged factory: four delivered, autofocus not (`results/live_build_17dec/README.md`)
- [x] Swapped in the new `eucentric_height` (Joseph's decision; same score, 12/12 stress cases). The other new skills stay out: find
      particles fails seed 906, raster count has the larger error, C2 is equal
- [ ] Jury disclosure: the teammates' factories used organizer check seeds as a final test after delivery (Suman: 100-104 for
      autofocus, 700-704 for eucentric; Yuqing: 110-114). Used once, not tuned on, but our official numbers on 100-104 and 110-114
      are therefore not on seeds those factories never saw. Seeds 900-909 were never used by any of them
- [ ] Jury disclosure: autofocus `thon_bias_nm=-33.6` was calibrated against the twin's true focus on three train seeds (Suman's run log)
- [ ] A teammate tries the setup on Windows or Linux (`setup.ps1` or `setup.sh`, then the self-test)
- [ ] Rerun the official scorer once on exactly the files we hand in
- [ ] Update `HOW_IT_WORKS.md`

## 4 Tell the jury
- [ ] Which factory made each skill we hand in; three different loops exist and the comparison between them is in
      `docs/factory_comparison/index.html`
- [ ] No loop solved `find_particles` from scratch today; the skill we hand in comes from earlier runs
- [ ] Hand edits: 2 lines in eucentric height, 2 numbers in C2 aperture
- [ ] C2 aperture has a small constant that came from the twin's true values
- [ ] Starting settings for find particles were found by hand with the true answers, then given to Claude
- [ ] Find particles was developed with the stage error taken out of the score, before that became the official rule
- [ ] Much of the rise from 0.744 to 0.974 comes from the organizers' change, not from us
- [ ] We have not shown that better prompts, experiments or the knowledge base help; no comparison was run. The knowledge base and `config.py` came after the five skills

## 5 Only if there is time
- [ ] Let the factory build a skill for Sukriti's astigmatism task (new Claude calls, needs Joseph's OK). Task and check are in our branch
- [ ] Compare the old and the new prompts (new Claude calls, needs Joseph's OK)
- [ ] Bayesian estimate and tuning: name it as future work in the write-up

## Done today
- [x] Updated to the organizers' new twin and scorer
- [x] C2 aperture repaired after the rule change
- [x] Mac-only parts removed (tested on one Mac only)
- [x] Picture gallery: `results/gallery/`
- [x] Scoreboard of all tests: `results/scoreboard/`
- [x] One settings file (`factory/config.py`) and a knowledge base (`knowledge/`), after Suman's and Tugba's factories
- [x] Ported from the team's branches: Justin's seed-overlap guard, his v6/v7 eucentric references and the backlash and height
      stress cases (checked on a Mac); Tugba's fix that keeps the factory's own measuring time out of a skill's run time;
      Sukriti's custom start/check registry; the teammates' task lessons
- [x] `tests/test_portable.py`: fails on `fcntl`, `signal.alarm`, `/tmp`, `caffeinate`, home paths and text files opened without
      `encoding="utf-8"`, so the repository cannot drift back to macOS-only
- [x] Three factories compared on the same tasks, seeds and scorer: `docs/factory_comparison/index.html`
