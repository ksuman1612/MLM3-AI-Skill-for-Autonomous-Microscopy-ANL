# How it works, in plain words

Read this first. The [README](README.md) has the commands and [CLAUDE.md](CLAUDE.md) the working rules.

## The idea

A microscope needs routine jobs done: focus the image, centre the aperture, count particles. An AI could do them live, but that is slow, costs
money on every use, and needs internet. So we use the AI **once**, to write a small Python program for each job, and test that program hard. After
that the microscope runs the program without any AI.

## The words

| Word | Meaning |
|---|---|
| **Twin** | a simulated electron microscope on your computer. It knows the true answer, for example the real focus |
| **Skill** | one Python file that does one job on the microscope, without AI |
| **Factory** | our tool. It asks the AI for a skill, tests it on the twin and sends the results back |
| **Prompt** | the text we send to the AI: rules, task, microscope commands, test results |
| **Seed** or **start** | a number that sets one random starting condition. Seed 1 always gives the same problem |
| **Experiment** | a small measurement the AI asks for before it writes the skill |
| **Evidence** | what we send back after a test: pass or fail, the images' measurements, the true values |

## What the factory does

1. **Send the prompt.** The AI (Claude Opus 5.5) has no tools and no access to our files. It sees only this text.
2. **The AI replies** with an experiment or with a complete skill.
3. **The rule checker reads the code.** It refuses forbidden things, such as reading the true answer from the twin.
4. **The twin runs it** from several starts, and our script measures the true result.
5. **If a start fails**, the code and the evidence go back to the AI, which writes a better version. Back to step 2.
6. **If all pass**, harder tests follow, and at the end an exam of 40 starts that the AI never sees.

The AI itself does not learn. What improves from version to version is the **code**, because the **evidence** in the prompt gets better.

## The tests

| Test | Starts | Does the AI see the result? |
|---|---|---|
| Train | 5 | yes |
| Validation | 15 | yes, if the skill gets that far |
| Stress (autofocus only) | 9, on harder samples | yes |
| **Exam** | **40** | **never** |
| Stress exam (autofocus only) | 12, on other samples | never |

Score of a skill = share of starts passed / (1 + mean seconds per start / 300). A skill that always passes in 9 s scores 0.97.

## The numbers we report

| Number | What it measures |
|---|---|
| **LLM calls** | how often we asked the AI, experiments included |
| **Tokens** | how much text the AI wrote |
| **Twin time** | real clock time the simulated microscope was in use while the factory tested: starting the twin, setting up each start, running the skill, taking images. It stands for the microscope time we would need. It does not include waiting for the AI, or tests we ran outside the factory |
| **Seconds per start** | how long the finished skill needs for one job. This one counts in the score |

Example, the last C2 run: 10.2 minutes of twin time. The skill ran 65 times, which took 9.4 minutes, 5.8 of them for the exam. Starting the twin and
preparing the starts took the other 0.8 minutes. We waited another 1.7 minutes for the AI.

Twin time is spent once, while building. Using the finished C2 skill takes about 9 seconds.

## What we have done

### Skill 1: autofocus, done
- **Job:** find the lens setting that gives a sharp image.
- **How:** the Fourier transform of a defocused image shows rings. Their spacing tells how far the lens is from focus. The skill takes 6 images at
  known lens steps and fits the rings.
- **Story:** the first draft passed all 40 exam starts, but only 2 of 9 hard starts, because it mistook noise in an empty view for rings. The repair
  added a test for empty views and a search for the sample: 6 of 9. Three more versions did not improve it.
- **Result:** exam 40/40, 13.6 s per start, score 0.957.
- **Limits:** fails on SrTiO3, Si3N4 and steel. The view starts empty there, and the skill also struggles on the crystal itself.

### Skill 2: C2 aperture, done
- **Job:** centre an aperture, so the beam grows and shrinks without moving sideways.
- **How:** the skill changes the beam size, measures how far the beam centre moves, and corrects the aperture from that.
- **Story:** the AI first ran an experiment to see how the beam responds. Its first skill always missed by about the same distance. A second
  experiment measured that distance, and one more repair fixed it.
- **Result:** exam 40/40, 8.7 s per start, score 0.972.
- **Limits:** the distance is a fixed number taken from the twin's true values. A real microscope needs its own calibration.

### Skills 3 to 5: eucentric height, particle finding, raster counting, done
- **Eucentric height:** put the sample at the height where tilting does not shift the view. The skill tilts, measures how far the image
  moves and corrects the stage height.
- **Particle finding:** report where the particles of a given size and shape are. This is the hardest of the five and the only one with a
  thin margin: the score needs an F1 of 0.60, and our skill sits near it.
- **Raster counting:** tile a region with images, stitch them and count the particles once each.

### Three factories, not one
Six people worked in parallel, and three of us built a **different factory**, not a different skill:

| Loop | How it asks the AI | What it is good at |
|---|---|---|
| Single reply (`factory/`, Joseph) | one message, one answer, then test and repair | cheapest; got furthest on the hard task |
| Stateless with a speed phase (Suman) | each call starts fresh; after the first pass it keeps asking for a faster skill | best and cheapest where a task yields in a couple of calls |
| Agentic workbench (Yuqing) | one AI session that may run its own measurements on the twin within a time budget | never collapsed on a task, and costs 3 to 20 times more |

On 17 December we let all three build the same task from scratch and scored the products on starts none of them had seen. No loop won
everywhere: the stateless loop was best on the two easier tasks and produced nothing at all on particle finding, where the single-reply
loop got furthest and the agentic loop ran out of its time budget. The full comparison, with what each run cost, is in
[docs/factory_comparison/index.html](docs/factory_comparison/index.html), and the plain summary is in
[docs/WRITEUP.md](docs/WRITEUP.md).

So this repository keeps **one frame**: one command, one rule checker, one set of task files, one seed split. The other loops sit inside
it as modes and as separate folders, and each skill we hand in is the one that scored best on the neutral test, whichever factory made
it.

### What it cost

| Skill | LLM calls | List price | Twin time |
|---|---|---|---|
| Autofocus | 6 | $2.68 | 85 min |
| C2 aperture | 5 | $1.90 | 19 min |
| All five together, first time round | 26 | $11.83 | 234 min |

The comparison of the three loops cost about $12 more, and is reported separately because it built skills we do not hand in.

## What we learned about the factory

- **A perfect score on easy starts can hide a weak skill.** The hard starts showed it.
- **Repair works when the evidence shows the cause.** When it did not (SrTiO3), more calls only made the code longer.
- **Experiments let the AI measure instead of guess.** We have used them on one task and have not compared with and without them.
- **Our own loop had a mistake.** Among failed versions with equal scores it kept the first, not the closest. It is fixed.
- **Asking for a faster skill after the first pass pays off.** The loop that does this produced the fastest skills of all three, and
  speed is what the score rewards once everything passes.
- **A cheap loop can stall completely.** On particle finding, eight versions of the cheapest loop never passed even the first start.
- **One run each is not proof.** The comparison ranks the loops on these tasks, on one machine, on one day. It does not settle which
  design is better in general.

## Where to find things

| Question | File |
|---|---|
| What exactly did we ask the AI, and what did it answer? | `results/<task>/<run>/callNN_prompt.md`, `callNN_reply.md` |
| Which versions failed, and why? | `results/<task>/README.md` |
| All numbers in one table | `results/SUMMARY.md` |
| The finished programs | `skills/` |
| The instructions for the AI | `factory/prompts/` |
