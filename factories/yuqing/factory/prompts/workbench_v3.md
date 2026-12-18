

## Workbench
The only shell command you may run is `../tool` (all others are refused):

| command | what it does |
|---|---|
| `../tool probe FILE.py --seed N [--params '{"k": 1}'] [--save NAME]` | runs `run(microscope, **params)` from FILE.py (your own probe script, same rules as a skill, no SKILL dict needed) on the twin, starting from the task's real start state for development seed N. Prints what `run` returned, any error, and the **ground truth at every frame** (true view centre, true defocus, height error, lighting, ...). |
| `../tool test --seed N [--save NAME]` | runs your skill exactly as the bench will and prints the bench's verdict (PASS/FAIL with the check's numbers), what it returned, and the per-frame truth. |
| `../tool offline FILE.py [args]` | runs an analysis script in this folder with no microscope (numpy, scipy, scikit-image, matplotlib; it may import your skill to test its analysis functions). |
| `../tool budget` | twin time used and left for this task. |
| `../tool help` | the format of saved data. |

`--save NAME` writes `data/NAME.npz`: every frame of that run, with the twin's truth for each frame. That includes a
per-pixel class map (hole / support / particle ...), a per-pixel particle-id map, and the particles in view with
their true sizes. Twin runs cost twin time from a budget per task; offline runs cost none.

## How to work (any task)
1. **Read** `TEM_PRIMER.md` (how a real TEM is operated) and `INSTRUMENT_NOTES.md` (facts the factory measured on
   earlier tasks). Both are hypotheses and starting estimates, not constants: verify by measurement what your method
   relies on, and adapt to the response you observe.
2. **Look before you build.** Your first probe reports the start state:
   - one frame as it starts, and what it shows (is the field lit? counts?);
   - stage, magnification, focus, beam setting.

   Compare this with the truth printed for that frame. The start state may not be ready to image.
3. **Measure every assumption your method depends on, before depending on it.** For example:
   - how the image moves when the stage moves (direction, scale, mirror);
   - whether the stage really goes where it reads;
   - how focus changes contrast and position;
   - the pixel size;
   - how long a frame takes.

   One probe can measure several things. Repeat a measurement on 2–3 seeds before calling it a fact.
4. **Develop image analysis offline.** Save frames from a probe, then compare your detector or estimator with the
   saved truth using `../tool offline` scripts. Iterate there; it is free. Only go back to the twin when you need
   new kinds of frames.
5. **Write the skill**, then `../tool test --seed 1`, then the other development seeds. When a seed fails, use the
   truth to find the cause and fix that cause; do not tune to the seed.
6. **Stop** when every development seed passes with a margin. The factory then runs seeds you have never seen.
7. **Record what you learned** about the instrument in `INSTRUMENT_NOTES.md`:
   - short facts with numbers, how they were measured, and on which seeds;
   - not answers to this task.

   Later tasks will read them. Keep earlier facts unless you measured them to be wrong.

**Keep `STATUS.md` current** (at most 10 lines; rewrite it after every `../tool test` and before long steps):
what passes, what fails and why, what you are trying, the next step. Each session is stopped at a time limit (every
`../tool` command prints the time used); the next session starts from this note and the files, nothing else.
If you find the task cannot be done under the rules, write a line `BLOCKED: <reason>` with the measurement that
shows it (the saved `data/NAME.npz` and the numbers). The factory stops on a BLOCKED line that names saved data;
without a measurement it is not accepted.

Ground truth is only for finding causes. Never put a truth value (a position, a focus value, a height, a count)
into the skill. Unseen seeds start elsewhere, and an independent reviewer rejects such skills.
