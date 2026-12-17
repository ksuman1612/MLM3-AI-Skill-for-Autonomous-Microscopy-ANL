# Hand-in checklist, challenge 3.13

**Deadline: Thursday 17 December 2026, 10:59 PM Chicago (11:59 PM EST).** Aim to hand in by 9 PM. Last updated 12:55 PM Chicago.

## 1 Must have
- [x] Five skills, one file each, in `skills/`; all pass the rule checker
- [x] Official scorer with the final rules: 50/50 on 10 starts, total 0.974 (with Suman's C2 skill)
- [x] Factory code, prompts, model name and version
- [x] Logs of our own development runs in `results/`
- [ ] **One-page write-up**: how the factory works, what it found hard, what the numbers show
- [ ] **Video, about 2 minutes**
- [x] Summary table `results/SUMMARY.md`: calls, tokens, cost, twin time, success for all five
- [ ] Find out where and how to hand in, and who presses the button (the organizers' README does not say)
- [x] Commit and push to `skill-factory`
- [ ] Merge everyone's work into one branch (not into `main` until Joseph says so)
- [ ] Check that the jury can open the repository
- [ ] Hand in

## 2 The team decides
- [ ] C2 skill: ours (3.2 s, two numbers changed by hand) or Suman's (1.3 s, made by a different factory)?
- [ ] Raster count: ours or Tugba's? Eucentric height: ours or Justin's? Run all of them through the same official check first
- [ ] One factory for the hand-in, or say clearly that there are several
- [ ] Who does the write-up, the video and the hand-in

## 3 Should do
- [ ] Make find particles more reliable: lowest F1 is 0.61, the limit is 0.60, and it failed once in the gallery run
- [ ] A teammate tries the setup on Windows or Linux (`setup.ps1` or `setup.sh`, then the self-test)
- [ ] Rerun the official scorer once on exactly the files we hand in
- [ ] Update `HOW_IT_WORKS.md`

## 4 Tell the jury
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
