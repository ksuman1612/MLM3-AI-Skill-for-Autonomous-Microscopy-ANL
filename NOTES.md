# Project notes: MLM3 challenge 3.13, AI skill factory (Team ANL)

Everything about this project in one place: the task, what we built, how each skill came about, every trick, what failed,
what we must tell the jury, and where the evidence is. Last update: 17 Dec 2026, evening.

**Contents:** [1 Status](#1-status) · [2 The challenge](#2-the-challenge) · [3 The factory](#3-the-factory) · [4 Cost](#4-cost-of-the-factory-runs) ·
[5 The five skills](#5-the-five-skills) · [6 Find particles in detail](#6-find-particles-in-detail) · [7 The twin](#7-what-we-learned-about-the-twin) ·
[8 Mistakes and corrections](#8-our-mistakes-and-corrections) · [9 Loopholes](#9-loopholes-found-and-not-used) · [10 For the jury](#10-what-we-must-tell-the-jury) ·
[11 Commands](#11-commands) · [12 Where things are](#12-where-things-are) · [13 Left to do](#13-left-to-do)

## 0 Update of 17 December 2026 (replaces the older numbers below)
- The organizers changed the twin and the scorer: exact stage moves in find particles and raster count, the same start for a seed
  whatever ran before, positions graded in the frame the skill sees, C2 task with the beam on the lens axis.
- New official result: 50/50 passes on 10 starts, total **0.974** (`results/official_17dec/README.md`). Old rules: 0.744.
- find particles: `skills/find_particles.py` is now the factory's own version (run 2, v03). The hand-made landmark version v5 is no
  longer needed; it stays in `evaluation/find_particles_landmark/drafts/`.
- C2 aperture: the update broke our skill (0/5). Two constants were changed by hand. Suman's skill is faster and also passes 10/10.
- Every test in one place: `results/scoreboard/README.md`, rebuilt by `evaluation/scoreboard.py`.
- Pictures of every skill and start: `results/gallery/README.md`, made by `evaluation/gallery.py`.
- The code no longer needs a Mac: `setup.ps1` for Windows, a timer instead of `signal.alarm`, `taskkill` on Windows (from Tugba's
  branch), lock file for four systems. Tested on one Mac only.
- `factory/config.py` (settings) and `knowledge/` (lessons) adopted from Suman's and Tugba's factories, after the five skills were made. Tested with a
  stand-in for Claude, not yet with a real call.
- Open risk: find particles passes with F1 as low as 0.61 (limit 0.60).

### Evening of 17 December: the three factories merged and measured

Three of us had built a **different factory**, not a different skill. Instead of arguing which to keep, every factory built the same
task from scratch and the products were scored with the organizers' own scorer on seeds 900-909, which no factory had ever seen.

| Task | Suman's loop | Joseph's loop | Yuqing's loop |
|---|---|---|---|
| `center_c2_aperture` | 0.995, 2 LLM calls, 32 s twin | 0.993, 1 call, 201 s twin | 0.963, 3 sessions, 562 s twin |
| `eucentric_height` | 0.993, 2 calls, 55 s twin | **0.750 (8/10)**, 5 calls (budget used up), 1353 s twin | 0.980, 3 sessions, 288 s twin |
| `find_particles` | no working skill (8 versions, best F1 0.45, limit 0.60) | 12/15 validation, 17/20 own exam, not reliable | not accepted: 3/5 held out, stopped at a 60 min time box |

Reading: no loop wins everywhere. The stateless loop with its speed phase is the best and cheapest where a task yields in a couple of
calls and it stalls completely where it does not; the agentic loop never collapsed and costs 3 to 20 times more; our single-reply loop
sits between and got furthest on the hard task. **Nobody's factory solved find particles from scratch today.** One run per factory per
task, one machine, several twins sharing the CPU, each factory with its own prompts and lessons: this ranks them on these tasks today,
it does not settle which design is better. Everything is in `docs/factory_comparison/index.html` and `results/factory_comparison/raw/`.

Consequences:
- `factory/` stays the frame (strict checker, seed split, task files, portable twin handling). The other loops come in as modes and as
  separate folders, and the write-up says that plainly instead of pretending there is one factory.
- The skills are picked per task from the neutral test, whichever factory made them. On those seeds our own `find_particles` fails seed
  906 at F1 0.58, so the thin margin noted above is now a measured failure, not only a risk.
- Ported from the teammates' branches: Justin's seed-overlap guard, his v6 and v7 eucentric references and the backlash and height
  stress cases (his claims re-checked on a Mac: v7 is 2 to 8 times more exact than v6 under stress, at about twice the run time, and
  the backlash setting is properly reset afterwards); Tugba's fix that keeps the factory's own measuring time out of a skill's run time
  and out of its time limit; Sukriti's custom start/check registry; the teammates' task lessons, minus the ones their own logs mark as
  outdated.
- `tests/test_portable.py` now fails the build on `fcntl`, `signal.alarm`, `/tmp`, `caffeinate`, home paths and text files opened
  without `encoding="utf-8"`, so the repository cannot drift back to being macOS-only.
- `main` carries the merged factory since 18:35 EST, pushed as a fast-forward; the previous five-skill set is the tag
  `handin-fallback`.
- Found while checking: `pixi run python evaluation/<script>.py` fails in a fresh clone because `PYTHONPATH` does not contain the
  project root; use `python -m evaluation.<script>` until that is fixed.
- Found while checking: challenge 3.13's own hand-in list does not ask for a video, and neither README says where to submit.

## 1 Status

| Skill | Best evidence | Time per start | Score | State |
|---|---|---|---|---|
| Autofocus | exam 40/40 | 13.6 s | 0.957 | done |
| C2 aperture | exam 40/40 | 8.7 s | 0.972 | done |
| Eucentric height | exam 40/40, before a 2-line hand edit | 20.7 s | 0.935 | done |
| Raster count | exam 19/20 | 39.8 s, loaded computer | 0.839 | done |
| Find particles | alone: 7/8 new starts, 4/6 starts used before. **In the official order: 0/5** | 64 to 194 s, loaded computer | 0 in the official order | not ready |

"Exam" means starts that Claude and we never looked at during development.

**All skills together, organizers' scorer, official order, one twin:**

| Starts | Skills | Passed | Challenge score |
|---|---|---|---|
| 100 to 104 | four (find particles missing, counts 0) | 20/20 | 0.760 |
| 110 to 114 | four | 19/20 (raster count, start 114, was 15.3 % off; limit 15 %) | 0.729 |
| 100 to 104 | all five, find particles v5 | 17/25: **find particles 0/5, raster count after it 2/5**, the other three 15/15 | **0.648** |

**Find particles v5 works alone but not in the official order, and it spoils raster count. Until that is fixed, the set without it scores higher (0.760).**

**Deadline: 17 Dec 2026, 11:59 PM EST.** Nothing after commit 47c68a7 has been pushed.

## 2 The challenge

- Microscopy Hackathon 3, challenge 3.13 "AI Skill Factory for Autonomous Microscopy". Organizers: Christoph Koch, Meng Zhao, Manish Kumar (HU Berlin).
- An AI writes small Python programs ("skills") for a microscope. The finished skills run **without any AI**, network or access to the true answers.
- Everything is tested on a **digital twin**, a simulated electron microscope (EDMORE, Titan 300 at 300 kV).

| Task | Start | Passes when |
|---|---|---|
| `tem_autofocus` | 0.5 to 3 um out of focus, 200 kx, gold on carbon film | focus error below 50 nm |
| `eucentric_height` | height wrong by tens of um, beam may be off the camera, 100 kx | height error below 0.5 um |
| `center_c2_aperture` | beam off centre and stretched, 20 kx | misalignment value below 0.01 |
| `find_particles` | powder of MgO cubes, gold spheres, ZnO needles | F1 at least 0.6 in a 6 x 6 um box (a match: within half the particle size + 5 nm) |
| `raster_count` | gold particles in a 2 x 2 um region | count within 15 % |

**Score of one skill** = share of starts passed / (1 + mean seconds / 300). The challenge score is the mean of the five; a missing skill counts 0.
The final test uses 3 unseen starts per skill.

**The organizers' answers (email to Suman, 15 Dec):**
- A skill is a function an AI agent may call, but it does not use AI itself.
- The jury judges the factory together with the skills, and looks at AI calls and twin time per working skill.
- The factory may use the true answers while developing. Tuned numbers may be built into a skill. A skill should still measure and adapt while it runs.
- Any AI model is fine.

**To hand in:** the folder of skills; the factory (loop, prompts, model name and version, how it is called); a log of every development run with a
summary table; a one-page write-up; a video of about 2 minutes. Ideally another person can run the factory again from our instructions.

**The team's big questions for the write-up:** why keep skills instead of letting an AI control the microscope live, and when should a microscope
think from scratch or reuse a tested skill?

## 3 The factory

**The loop** (`factory/loop.py`):
1. Send Claude the rules, the task, the microscope commands and any earlier results.
2. Claude replies with an **experiment** (a small measurement) or a complete **skill**.
3. The **rule checker** reads the code before anything runs.
4. A **fresh twin** runs it from several starts, and our script measures the true result.
5. If a start fails, the code and the measurements go back to Claude, which repairs the skill.
6. It stops when every test passes, when the calls are used up, or after three versions without improvement. The best version takes the exam once.

| Test | Starts | Does Claude see the result? |
|---|---|---|
| Train | 1 to 5 | yes |
| Validation | 21 to 35 | yes, when a skill gets that far |
| Stress (autofocus only) | 9, on difficult specimens | yes |
| Exam | 501 to 540 (501 to 520 for the two particle tasks) | never |
| Stress exam (autofocus only) | 12, on other specimens | never |

**The model:** Claude Opus 5.5 (`claude-opus-5-5`), through the Claude Code command line: `claude -p --model opus`. It gets no tools, no settings and an empty
folder, so it sees only our text. One function (`factory/llm.py`), so another model can replace it.

**The rule checker** (`factory/checker.py`) allows only numpy, scipy, skimage, math, time and the microscope's own types. It refuses `eval`, `open`,
`getattr`, `setattr`, file and network access and everything starting with `twin.`. The official test does not check this. It stopped two
drafts (autofocus run 2 v01, height v02).

**Improved along the way:**
- Claude can measure before it writes (experiments on starts 1 and 2).
- Versions with equal scores are ranked by their remaining error. Before, the loop kept the first one and examined the wrong C2 version.
- For the particle tasks Claude sees the true particles, its own positions and the hidden stage error during development.
- Every run stores its prompts with an ID, so prompts can be compared (`factory/prompt_eval.py`). We have not run that comparison.
- A test mode without the stage error, for find particles only. **Not official.**

## 4 Cost of the factory runs

| Skill | Run | AI calls | Output tokens | List price | Twin time | Outcome |
|---|---|---|---|---|---|---|
| Autofocus | 1 | 1 | 9,227 | $0.20 | 13 min | exam 40/40 |
| Autofocus | 2, repair on hard specimens | 5 | 87,391 | $2.48 | 73 min | exam 40/40, stress 2/9 to 6/9 |
| C2 aperture | 1 | 4 | 47,503 | $1.58 | 8 min | 0/40 |
| C2 aperture | 2, repair | 1 | 11,967 | $0.33 | 10 min | exam 40/40 |
| Eucentric height | 1 | 3 | 28,968 | $0.88 | 26 min | exam 40/40 |
| Raster count | 1 | 3 | 30,113 | $0.86 | 31 min | exam 19/20 |
| Find particles | 1 | 6 | 126,335 | $4.40 | 28 min | 0/5 |
| Find particles | 2, stage error removed | 3 | 40,040 | $1.10 | 45 min | 18/20, not official |
| **Total** | **8 runs** | **26** | **381,544** | **$11.83** | **234 min** | |

Twin time is clock time of the factory's tests. It leaves out waiting for Claude and all work by hand, which was a lot for find particles.

## 5 The five skills

Full version tables: [overview](docs/how_we_got_here/README.md) and one page per skill in `results/<skill>/README.md`.

![Score of every version](docs/how_we_got_here/progress_all_skills.png)
![Before and after each skill](docs/how_we_got_here/before_after.png)

### Autofocus
- **How it works:** takes a short series at different focus settings, fits the rings in the Fourier transform (Thon rings) of all images together, goes to focus and checks with new images. An empty view is recognised, and the skill looks for material at low magnification.
- **What failed first:** on a hole in the film it fitted pure noise (fit quality 0.385, limit 0.35) and followed it.
- **Other specimens:** 29/39, against 27/39 for our hand-made v4. Gold at 410, 660 and 1050 kx: 9/9, against 7/9.
- **Still fails:** SrTiO3, Si3N4 and steel, 0/3 each. The start view is empty and the material is 10 to 32 um away. Even when placed on the material it passed only 1 of 5; we do not know why.
- **Its self-check** never said "verified" when it was out of focus in these tests.

**The hand-made versions** (for comparison, not part of the factory):

| Version | Idea | Result |
|---|---|---|
| Organizers' example | lowest contrast in 27 images | 4/5, 29 s |
| v1 | add a known +4.2 um so the sign is certain, read the size from the rings | 9/10, 1.8 s |
| v3 | fine measurement on both sides of focus, averaged | 28/40, then 40/40 on the same starts after a twin restart |
| v4 | as v3, moves to a neighbouring area if there are no rings | 40/40, 3.5 s, 0.988 |

v4 is faster on normal starts. The factory's skill does better on difficult ones.

### C2 aperture
- **How it works:** fits the edge of the beam at two C2 settings. If the aperture is centred, the beam centre does not move between them. Corrects beam shift, astigmatism and aperture, then confirms with a second pair.
- **What failed first:** it always stopped at the same distance from the scored centre. Two experiments measured that distance: about (4.85, 3.26) um.
- **Limit:** that distance is a constant taken from the twin's true values. A real microscope needs its own.

### Eucentric height
- **How it works:** centres and spreads the beam, tilts the specimen left and right by 0.5, 4 and 12 degrees, measures how far the picture moves, and corrects the height. It learns the direction of Z from its first move.
- **What failed first:** the rim of the beam looked like a specimen that does not move. Now the rim is masked.
- **Hand edit:** it left the C2 lens at 0.320 instead of 0.457, so the C2 skill after it failed 0/5. Two lines by hand put the beam back. The exam was run before this edit; both official-order checks (10/10) after it.

### Raster count
- **How it works:** one 20 kx picture, slightly out of focus, covers the whole region. No tiles, no double counting.
- **What failed first:** the edge of a hole in the film gives a chain of false particles and can double the count. Connected chains of 60 nm or more are now removed, and peaks closer than 12 nm are merged.
- **What limits it:** counting is good to about 2 %, but the total error is about 6 %, because the stage is not exactly where it says (measured on 40 starts).

### Find particles
See the next section.

## 6 Find particles in detail

### The problem
- The stage covers only about **84 %** of each x/y move, with a random part of about 10 %. The reading does not show it, and the errors add up.
- So the skill found the particles correctly but gave wrong positions: 0/5. With the error removed: 18/20 (not official).
- A small particle must be placed to within 10 to 20 nm, after the stage has gone wrong by several um.

### The idea
The copper grid window is a fixed mark: 90 um wide, corners rounded with a radius of 6 um, centred on the specimen's origin. The skill
1. goes to a corner of the window, near (42.2, 42.2) um,
2. works out its true position there from several pictures,
3. follows the particles back to the start in overlapping pictures,
4. takes the measuring picture and lists the particles.

![The corner with an old map, after the tilt, and the model](evaluation/find_particles_landmark/images/fresh_map_and_model.png)
![The possible positions shrink with each picture](evaluation/find_particles_landmark/images/position_narrows_down.png)

### Settings
| What | Value |
|---|---|
| Magnification | 8300x, field 7.15 um |
| C2 lens | 0.70 |
| Focus for the measuring picture | 16 um under focus; one picture shows about 97 % of the particles |
| Measuring picture | 2048 px |
| Pictures for finding the way | 512 px, 0.3 s |
| Limit for a fit to count as right | 0.036 (right positions 0.02 to 0.03, wrong ones above 0.04) |
| Pictures that must agree | 6 |

### Tricks that work
1. **Use the corner, not a straight edge.** One corner picture limits x and y together.
2. **Know how the copper is drawn.** The twin draws it on points 1047 nm apart and fills in between, and multiplies that with a second drawing (the live map, points 1042 nm apart). Each point is open or copper, so each picture rules out positions.
3. **Force a fresh map.** The twin mixes older maps into the picture. Tilting the holder by 0.01 degrees makes it draw a new one.
4. **Check that the tilt happened.** After a change of direction the twin ignores small tilts (backlash). The skill reads the tilt back and pushes further. This was the biggest single improvement.
5. **Keep the tilt tiny.** At 0.1 degrees the edge of the thick copper moves by about 40 nm. We stay within 0.03.
6. **Measure where the fresh map is centred.** It can be off by 20 to 250 nm, because the stage is still settling.
7. **Be strict, and start again if the pictures disagree.** One start was accepted after 4 pictures and was 125 nm off.
8. **Choose each small move so that it splits the remaining positions best.**
9. **Follow the particles in overlapping pictures.** Usually 1 to 5 nm error per step. Mask the dark copper first.
10. **Check every match.** Right matches scored above about 30, the one wrong match we traced scored 5. Below 20 the skill goes half a step back and looks again.
11. **Search far enough.** One step fell 2105 nm short, just outside the 2000 nm we searched. Now 3000.
12. **Limit the last match to 60 nm.** The stage stands still there, and a wide search probably caused jumps of 170 to 1050 nm.
13. **Small pictures** take about half the time of 1024 px and are good enough for finding the way.

### Versions and results
| Version | Change | Official check |
|---|---|---|
| Factory run 1, v04 to v06 | several detectors | 0/5 each |
| Factory run 2, v03 | good detector; stage error removed for the test | 18/20, not official |
| v1, v2 by hand | copper corner added | v2: known starts 5/6, new starts 2/6 |
| v3 | last match limited to 60 nm | 6/12; new starts 2/6 |
| v4 | every tilt is checked | only traced: 6/6 find a position, 5/6 within about 14 nm |
| **v5**, in `skills/` | 6 pictures must agree; weak matches are checked | **11/14; new starts 7/8** |

**What still fails in v5:** starts 1, 29 and 37. They end only 17 to 38 nm off, but their particles are very small. Next: better accuracy, then speed.

### Why v5 failed in the official order
Find particles runs after the height and aperture tasks, which misalign the microscope on purpose. Our skills correct only what their task asks for; the rest stays. All measured, starts 100 to 104:

| What was left over | Size | Effect | Fix |
|---|---|---|---|
| Tilted beam (rotation centre) | 4.4 mrad, normally 0.17 | 16 um out of focus, everything appears 60 to 70 nm away | v6: compare pictures 6 and 12 um under focus, tilt the beam back. One correction: 4.6 to 0.06 mrad |
| Dim beam (misaligned gun) | about 6 times darker | noise is counted as particles: 471 found, 194 there | v7: measure the brightness, expose longer. Costs almost no time on the twin |
| Our own bug: small tilts ran away | -0.15 degrees instead of 0.03 | probably why two starts found no position | v6: the tilt turns round in time |
| Stage error left for raster count | several um | raster count looks at the wrong area | v6: travel in 0.5 um steps, so random errors average out: 0.4 to 4 um left, raster count 4/5 again |

v6: find particles still 0/5 in the official order (F1 0.08 to 0.49), because of the dim beam.
v7: 1/5 (F1 0.36, 0.11, 0.63, 0.0, 0.56), raster count after it 3/5, 173 to 384 s per start.
v8 (narrow the position to 10 nm, leave a spot when stuck): worse. 0/3, then the test crashed. On start 100 the corner was right to 10 nm, but the walk back ended 20 nm off. 528 to 1595 s per start, on a very busy computer.

**Decision proposed on 16 Dec:** hand in the four working skills and take `skills/find_particles.py` (v5) out, because it lowers the total (0.648 against 0.760).

![The same area on a clean and on a misaligned microscope](evaluation/find_particles_landmark/images/clean_and_misaligned_microscope.png)

**Lesson:** test a skill in the state the earlier skills leave behind, not only on a fresh microscope.

### Tried and dropped
- View of the whole window at 460x: 120 to 150 nm error.
- Zooming in on the copper edge: the twin does not draw it any sharper.
- Straight edges with a calibration table: the old maps spoiled the calibration.
- Jumping back to the start and recognising the place: the jump lands several um away.
- Tilting the second axis to get a fresh map: this holder has no second axis.
- Predicting the stage error from the twin's fixed random numbers: possible, but **that would be cheating. Not used.**

## 7 What we learned about the twin

**State**
- Settings survive from one run to the next (stage height, aperture, lenses). We start a fresh twin for every factory test.
- One program per twin. Two programs on one twin spoil each other's results.
- The official test runs all skills on one twin, in order. A skill must put everything back.

**Stage**
- Moves in x and y fall short, see section 6. The view also drifts, by up to 2 um within minutes.
- Small tilts are ignored after a change of direction.
- The height error at the start is 18 to 45 um on starts 1 to 5, not the 2 to 15 um in the scorer's notes.

**Images**
- An empty view is common. It is pure noise, with a contrast of 0.022 at 512 px and 0.2 s.
- Particles are invisible in focus at 20 kx. Out of focus they show.
- Atoms appear from about 660 kx. Those images take 7 to 45 s (organizers' README).
- The built-in aperture centring answered "Good" without passing. Always check independently.

**Speed**
- Close the twin's window when measuring time: the same run took 70 s with it and 29 s without.
- Our Mac was busy with other work (load 30 to 100), so our times for raster count and find particles are too long.

## 8 Our mistakes and corrections
- **"The stage error cannot be measured."** Wrong. The copper corner shows it.
- **First autofocus result (9/10) was too optimistic.** New starts showed the weakness. Always report starts nobody has looked at.
- **v3 against v4 was not a fair comparison.** v3 failed because the twin had drifted; after a restart it passed the same starts.
- **Claude's last explanation for SrTiO3** (material a few um to one side) was wrong. We measured 32 um.
- **A wrong noise level** (0.0093 instead of 0.022) spoiled our first search for material. Repeated.
- **The loop examined the wrong C2 version**, because it kept the first of two equal scores. Fixed.
- **Testing skills one by one hid the C2 lens problem.** Only the official order showed it.

## 9 Loopholes found and not used
- **Autofocus:** setting the focus to 0 without taking a picture passes 5/5. Our factory adds a hidden height offset, so this trick gets 0/5 there.
- **Raster count:** always answering 225 would pass about 96 % of the starts.
- **Stage error:** it comes from fixed random numbers and could be predicted.

We should tell the organizers about all three.

## 10 What we must tell the jury
1. **Eucentric height has 2 lines edited by hand.**
2. **C2 aperture has 2 numbers changed by hand** after the rule change of 17 December, and a small constant that came from the twin's true values.
3. **Find particles got starting settings found by hand** with the true answers. Its factory run took the stage error out of the score before that was the official rule.
4. **Much of the rise from 0.744 to 0.974 comes from the organizers' change,** not from us.
5. We have not shown that experiments or better prompts help, because we ran no comparison.
6. The hand-made find particles versions (v1 to v8) used the grid shape and knowledge of how the twin draws copper. They are not handed in.

## 11 Commands
```sh
./setup.sh                                                  # once: gets the twin and the organizers' kit
pixi run python -m factory.selftest                         # checks the setup, no AI call
pixi run python -m factory.loop center_c2_aperture --calls 5  # builds a skill (needs Claude Code, costs AI calls)
pixi run python evaluation/official_check.py skills --first-seed 100 --seeds 5   # all skills, official order
pixi run python -m factory.report                           # rebuilds results/SUMMARY.md
```
A second run at the same time needs its own port, for example `--port 7540`.

## 12 Where things are
| What | Where |
|---|---|
| The finished skills | `skills/` |
| The factory and its prompts | `factory/`, `factory/prompts/`, `tasks/` |
| Every factory run: prompts, replies, code, scores | `results/<skill>/<run>/` |
| How each skill came about | `docs/how_we_got_here/README.md`, `results/<skill>/README.md` |
| Official scores | `results/official_*.json` |
| Official checks of find particles | `results/find_particles/landmark_v*_official_check_*.txt` |
| Pictures, recorded data, scripts and drafts of the copper work | `evaluation/find_particles_landmark/` |
| First measurements by hand for find particles | `evaluation/manual_find_particles/` |
| Other specimens and high magnification | `results/tem_autofocus/generalisation/` |
| Simple explanation of the factory | `HOW_IT_WORKS.md` |
| Rules for people and coding agents | `CLAUDE.md` |
| Hand-made autofocus | `reference/tem_autofocus_handmade_v4.py` |

Some landmark scripts contain paths of a temporary folder. About 1.7 GB of raw pictures are not kept in the project.

**Links:** [team repo](https://github.com/ksuman1612/MLM3-AI-Skill-for-Autonomous-Microscopy-ANL) ·
[challenge kit](https://github.com/christophys/MLM3_Challenges/tree/main/skill_factory) · [twin](https://github.com/ben-mengz/EDMORE)

## 13 Left to do
See [CHECKLIST.md](CHECKLIST.md).
