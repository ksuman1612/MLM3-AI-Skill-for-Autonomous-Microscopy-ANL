# One-page write-up: AI skill factory for autonomous microscopy

Team ANL, Microscopy Hackathon 3, challenge 3.13. 17 December 2026.

## How the factory works

![The factory: each job goes to the loop with the best record on it, every skill enters the same contest, and the five finished skills run without Claude](workflow/factory_visual.png)

*The factory, and the five finished skills on three practice starts (1 to 3). The pictures show what a skill does; they are not test
results. Autofocus: the rings around the gold particles disappear in focus. Eucentric height: a flat (red) and a tilted (blue-green)
picture on top of each other, which agree when the height is right. C2 aperture: the beam centre at two intensities, which meet when
the aperture is centred. Find particles: blue found, orange missed, yellow wrong. Raster count: blue marks every true particle. The
last two show part of the picture, and their numbers are for the whole scan. Numbers: `results/gallery_workflow_figure/log.json`.*

A task file (`tasks/<task>.yaml`) holds the goal, the pass rule and which seeds play which role. The factory sends the LLM one
prompt: the rules, the microscope commands, the task, the lessons in `knowledge/`, and the evidence from earlier versions. The LLM
answers with a complete skill, or with an experiment, a short piece of code that measures something on two train seeds.

A static rule checker (`factory/checker.py`) reads the code before anything runs. It allows numpy, scipy, skimage, math and time,
and refuses `eval`, `open`, `getattr`, `setattr`, file and network access and anything starting with `twin.`. It stopped three
drafts in our own runs (`results/SUMMARY.md`). A fresh twin then runs the skill on train seeds 1 to 5, then on validation seeds 21
to 35. The failures, a per-image trace and the true values of the train seeds go back to the LLM, which repairs the skill. The loop
stops when every stage passes, when the call budget ends, or after three versions without a new best. The best version takes the
exam once, 40 unseen seeds. The delivered skill is plain Python with `SKILL = {...}` and `run(microscope, **params)`, and calls no
LLM.

The LLM never sees the exam seeds, the organizers' check seeds, the stress-exam specimens, or any true value outside the train
seeds, and `factory/config.py` refuses to start a run whose seeds overlap any of those. It gets no tools and no access to our files.

Three loop styles came out of three factories built on their own and merged today. Joseph's sends one reply per call through
`claude -p` and does every twin test itself. Suman's calls the Anthropic SDK statelessly on 3 train and 3 held-out seeds, then
keeps asking for a faster skill until the score gain falls below 0.005. Yuqing's runs one agent session with a workbench tool and a
twin-time budget of 3600 s, so the LLM tests its own drafts, and a reviewer model calls the result clean, suspect or a cheat. Side
by side: `docs/factory_comparison/index.html`.

## What was hard

The scoring rules changed during the challenge. Under the rules before 17 December our five skills scored 0.744, the mean of 0.760
on starts 100 to 104 and 0.729 on starts 110 to 114 (`results/official_100-104.json`, `results/official_110-114.json`). Under the new
rules the same work scores 0.974 (`results/official_17dec/README.md`). Most of that rise is the organizers' change, not ours.

A skill must measure its own start state, and constants that fit only our seeds are not allowed. This bit twice. Our C2 aperture
skill carried an offset of about (4.85, 3.26) um taken from the twin's true values, and when the rule change removed the lens-axis
offset it corrected for, it went to 0 of 5 (`results/official_17dec/before_c2_fix_100-104.txt`). The eucentric height skill left the
C2 lens at 0.320 instead of 0.457, so the next skill in the official order failed. Only the full in-order run showed it.

`find_particles` passes with little room. Over the official run its F1 ranged from 0.61 to 0.91 against a limit of 0.60, and in the
gallery run start 103 failed at 0.597 (`results/official_17dec/README.md`, `results/gallery/README.md`).

Eucentric height is where one loop ran out. Joseph's factory spent all 5 calls on two experiments, two versions that failed 0 of 5
on train, and a fifth that passed train 5/5, validation 12/15 and its own exam 39/40. On neutral seeds it reached 8 of 10
(`results/factory_comparison/raw/built2_joseph/`). Its own validation rate matched those seeds exactly. Its own exam did not.

## What the numbers show

Each factory built three skills from scratch, and the organizers' own scorer graded the products on seeds 900 to 909, which no
factory had seen. Evidence for every row: `results/factory_comparison/raw/`.

| C2 aperture | Passed | Skill time | Score | LLM use | Twin time | Cost |
|---|---|---|---|---|---|---|
| Suman | 10/10 | 1.5 s | 0.995 | 2 calls + 1 lessons | 32 s | $0.57 estimated |
| Joseph | 10/10 | 2.1 s | 0.993 | 1 call | 201 s | $0.16 list price |
| Joseph, knowledge off | 10/10 | 2.0 s | 0.993 | 3 calls | 272 s | $0.62 list price |
| Yuqing | 10/10 | 11.6 s | 0.963 | 3 sessions, 49 turns | 562 s | $1.04 logged |

| Eucentric height | Passed | Skill time | Score | LLM use | Twin time | Cost |
|---|---|---|---|---|---|---|
| Suman, lessons on | 10/10 | 2.0 s | 0.993 | 2 calls + 1 lessons | 55 s | $0.51 estimated |
| Yuqing | 10/10 | 6.2 s | 0.980 | 3 sessions, 36 turns | 288 s | $1.02 logged |
| Suman, lessons off | 10/10 | 6.4 s | 0.979 | 3 calls | 78 s | $1.05 estimated |
| Joseph | 8/10 | 20.0 s | 0.750 | 5 calls, 2 experiments | 1353 s | $1.38 list price |

| Find particles | Joseph | Yuqing | Suman |
|---|---|---|---|
| Outcome | delivered, not fully passing | not accepted, stopped at the 60-minute time box | no passing version |
| Its own best result | 12/15 validation, 17/20 exam | 5/5 dev, 3/5 held-out, needs 4 of 5 | best F1 0.45 on seed 1, limit 0.60 |
| Seeds behind that verdict | 40 | 10 | 1, the loop stops at the first failure |
| LLM use | 8 calls, 2 experiments | 2 sessions, 84 turns in the draft | 8 calls + 1 lessons, 8 versions |
| Twin time | 939 s | 1757 s | 250 s |
| Cost | $2.45 list price | about $4.09, part estimated | $6.96 estimated |

No loop wins everywhere. The cheap stateless loop is the best of the three where a task yields in a couple of calls, and it stalls
completely where it does not. It never got past one seed on find particles. The agentic loop never collapsed and solved both easier
tasks from the principle alone, at 3 to 20 times the money and twin time. The single-reply loop sits between, and its larger seed
counts made it the most honest judge of its own work. On whether lessons help there is one measurement, the two C2 rows above.

This comparison does not establish a ranking. One run per factory per task, on one machine with several twins sharing the CPU, so
differences under a second mean nothing. The cost figures are three kinds of number, an estimate from tokens, a list price for a
subscription call, and a logged cost, so only their order is safe. Each factory ran as delivered, with its own prompts and lessons.
Joseph's find particles run was handed a hand-found recipe in the task file, Suman's had neutral task wording only.

## What the jury should know about the delivered skills

Each skill we hand in is the one that did best on the neutral seeds 900-909, whichever factory made it. The organizers' scorer was
then run once on exactly these five files, on their suggested starts 100-104 and 110-114
(`results/official_17dec/final/official_100-104.json`, `official_110-114.json`):

| Skill | 100-104 | 110-114 | Made by | Hand work |
|---|---|---|---|---|
| `tem_autofocus` | 5/5, 0.7 s, 0.998 | 5/5, 0.7 s, 0.998 | Suman's factory | one generic attribute walk replaced by four explicit readers, to pass our rule checker; same output on dev seeds 1-5 |
| `eucentric_height` | 5/5, 1.7 s, 0.994 | 5/5, 0.994 | merged factory, Suman's loop | none |
| `center_c2_aperture` | 5/5, 1.3 s, 0.996 | 5/5, 1.5 s, 0.995 | Suman's factory | none |
| `find_particles` | 5/5, 27.0 s, 0.917 | 5/5, 20.0 s, 0.938 | Yuqing's factory | her `raster_count` code copied into the file so it stands alone; same output on dev seeds 1-5 |
| `raster_count` | 5/5, 7.2 s, 0.977 | 5/5, 6.6 s, 0.979 | Yuqing's factory | none |
| **Total** | **25/25, 0.976** | **25/25, 0.981** | | |

The totals were measured with an earlier eucentric skill of equal score. We replaced it with the one the merged factory built live, because
the earlier one failed 6 of our 12 harder starts; the new one passes all 12, but it was repaired against them. The exact set we hand in
scored 25/25, 0.979 on 100-104 (`results/official_17dec/final/official_100-104_new_eucentric.json`).

The previous set, made with Joseph's loop, scored 0.973 on the same starts and is kept as the git tag `handin-fallback` and in
`results/<task>/previous_handin/`. None of the five skills we hand in was made by Joseph's loop: his loop is the frame of the
repository, the skills come from the loops that did best on each task.

What these skills still carry, read from their source (`results/*/README.md`, section "Hand-in file"): the autofocus has a fixed
bias of -33.6 nm that was calibrated against the twin's true focus on three training seeds; the C2 skill makes one
correction without a confirming image, and so does the eucentric skill when its first reading is clear, with the direction of the tilt shift fixed in the file; the raster count assumes a default focus when its fit fails. None of these breaks a rule, and
all of them would need checking on a real microscope.

The development log of each delivered skill is in `results/<task>/development_log/`. Two of the teammates' runs used organizer
check starts once as a final test after delivery (Suman's 100-104 and 700-704, Yuqing's 110-114); none tuned on them, but the
starts no factory ever saw are 900-909.

The merged factory was then run live on all five tasks (`results/live_build_17dec/README.md`). Suman's loop delivered four skills in 70 minutes;
autofocus reached 8 of 9 of our stress cases and delivered nothing. On seeds 900-909 the new C2 and eucentric skills equal the ones
above, the new raster count is faster but less exact (largest error 5.5 % against 1.5 %), and the new find particles fails one start.
That run also exposed three bugs in our harness, now fixed. The fallback to Yuqing's loop
first failed on two start-up faults; with both fixed it built a C2 skill in one session (10/10, 0.975 on seeds 900-909). Each task now goes
straight to the loop with the best record on it: `find_particles` to Yuqing's, the rest to Suman's, with the other loop as fallback and Joseph's as
backup when both deliver nothing. This
routing comes from our own test results on these five tasks, so it saves time here and says nothing about a new task, which starts with
the cheaper loop. It was checked with a dry run, not with a live build.

Limits of this evidence. Each skill was scored on 10 neutral starts and 10 check starts, and the organizers grade on 3 they keep
hidden. The `find_particles` skill has the most margin of any we had (lowest F1 0.80 on the neutral starts, limit 0.60) but is also
the slowest, 20 to 27 s per start. The set has been run on one Mac only, with other twins running, so the times are upper bounds. We have not shown that our prompts or
our experiments help, because we ran no comparison over them.
