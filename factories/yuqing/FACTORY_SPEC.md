# SPEC: the skill factory (Challenge 3.13)

## 1. Role
A Python loop that, without a human, has an LLM draft a skill, runs it on the TEM twin, reads the result with the
twin's ground truth, repairs it, tunes it and stops: for each task of the bench, in the order `tem_autofocus` →
`eucentric_height` → `center_c2_aperture` → `find_particles` → `raster_count` (later skills may call accepted
earlier ones). It minimises three costs, all logged: **LLM calls**, **loops** (draft → run → read → repair) and
**twin time**, without giving up success on unseen seeds. Two levels: the **inner loop** develops one skill; the
**outer loop** improves the factory itself (prompts, harness, twin use), scored by the factory score of §5.

## 2. Expectation
```sh
cd skill_factory; ../.venv/bin/python -m factory run --task tem_autofocus   # one task; `--task all` = clean 5-task run
../.venv/bin/python -m factory optimize --candidates configs/v1.json --reuse   # outer loop → versions.csv
../.venv/bin/python -m factory report      # summary table + plots; `baseline` scores a skill, no LLM
```
**Good result:** every skill passes ≥ 4/5 on seeds 100–104, run time ≤ 300 s, with few LLM calls and loops per task.
**How you check it yourself:** `report` writes, per task, (1) a *table*: loops, LLM calls, turns, tokens, twin time,
twin runs, frames, success on development / held-out / 100–104 seeds, mean run time, score; failed attempts and why;
(2) *plots*: success and score against loop number, with every LLM call marked (a good run climbs in few calls),
and the task's own check plot (e.g. the particle overlay of `SPEC.md`; start vs end defocus / height error / C2
offset per seed; true vs counted particles).

## 3. Context
Organisers score each skill on 3 unseen seeds; the jury counts LLM calls and twin time per working skill and wants a
re-runnable factory, its prompts, model, logs and a one-page write-up (README, "What to hand in"). The LLM starts from
the README's task table only (operator choice); `find_particles` also gets `SPEC.md`. No limit on calls or twin time,
but both are minimised. Development machine: Apple M3 Pro, 11 cores, 18 GB; written into the log.

## 4. Input
**LLM:** Claude Code headless, one call = `claude -p <prompt file> --output-format json --model <pinned>`, with only
file read/write allowed: the LLM writes the skill file and cannot run the twin itself, so every twin run is made and
timed by the loop. Logged per call: model name/version, tokens in/out, turns inside the call, duration.
**Prompts (files, handed in):** *system* — rules (no LLM/network/`twin.*` in `run`; adapt at run time), the README's
AutoScript call table, skill format, the example skill, the score formula; write numbers as `SKILL["parameters"]`
with ranges; split each skill into `acquire` and `analyse`. *task* — the README row (+ `SPEC.md`). *repair* — the
code, every seed's result with ground truth (e.g. defocus per step; missed / false particle positions per tile), the
traceback, and a short list of earlier attempts and why they failed, so ideas are not repeated.
**Seeds:** development 1–5 (detailed feedback); held-out 50–54 (only pass count reaches the LLM; for
`tem_autofocus` they start from a random stage-Z offset of 1–3 µm, because on the bench the in-focus setting is the
same on every seed, so a hard-coded value would pass); 100–104 never used
before the final check. **Output:** `skills/<task>.py`, `log/<task>.jsonl`, `log/summary.csv`, `report/`.

## 5. Parameters
**Loop per task:** (1) draft (1 LLM call). (2) Script checks: syntax, banned calls, a never-touch list (HT, gun,
apertures except in `center_c2_aperture`, tilt) through a logging wrapper around the microscope client that also
counts frames and moves — failures go back without a twin run. (3) Staged runs: 1 dev seed → 5 dev seeds → 5
held-out. (4) Repair (1 LLM call with all evidence). (5) **Accept** when dev 5/5 and held-out ≥ 4/5. (6) **Tune
without LLM:** step the speed parameters (sweep span, steps, exposure, tile size) down while dev + held-out still
pass; keep the fastest. (7) If only `analyse` changed, re-run it on the recorded frames instead of the twin.
**Outer loop (improves the factory):** a factory *version* = prompt files + harness switches (feedback detail,
pre-twin checks, seed staging, replay, tuning steps), all in one config file. *Factory score* of a version: gate —
its skills reach at least the best version's held-out success; then **cost per working skill** = LLM calls/C₀ +
loops/L₀ + twin minutes/T₀, summed over tasks ÷ accepted skills, relative to the first version v0 (equal weights,
since the organisers give none; < 1 = better). Each round: one LLM call reads the logs of the last version (which
repairs were wasted, which failures repeated, where twin time went) and proposes **one** change to a prompt or a
switch; the new version runs on the *development tasks* `tem_autofocus`, `eucentric_height`, `find_particles`, twice
(LLM runs vary); keep it only if its mean score is better and the gate holds. Stop after 3 rounds without gain.
Then confirm on the untouched tasks `center_c2_aperture`, `raster_count`. **Honest numbers:** the outer loop's own
calls and twin time are logged and reported separately; the hand-in table comes from one clean run of the best
version on all 5 tasks from scratch.
**Never:** feed held-out details or seeds ≥ 100 to the LLM; let ground truth enter a delivered skill.
**When it fails:** 3 repairs in a row without progress (success count, then mean error / F1) → stop the task, keep
the best version, log "unfinished" and why. Twin down or crash → retry the run once, then pause the task and log it.

## 6. Examples
**Baseline (known):** the hand-written `example_skills/tem_autofocus.py`, scored by `factory baseline` on the same
seeds and machine (seed 1: ok, 10.6 s, 27 frames here; 152–170 s in `example.ipynb` on another machine). The
factory's `tem_autofocus` must beat it: dev 5/5, held-out ≥ 4/5, fewer frames and shorter mean time than the baseline. **Log checks:** number of `claude -p` calls in the log = number of call records; logged twin time = sum of
bench run seconds (± 1 %); replaying `analyse` on recorded frames gives the same output as the live run (identical).
