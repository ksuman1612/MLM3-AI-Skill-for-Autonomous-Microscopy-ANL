# SPEC: `eucentric_height` skill

## 1. Role
A TEM operator's routine that brings the specimen to the eucentric height with stage Z, run by the bench with no
LLM and no `twin.*` calls.

## 2. Expectation
```python
skills.evaluate(ROOT / "skill_factory" / "skills", seeds=(1, 2, 3, 4, 5), tasks=["eucentric_height"])
```
```sh
python -m mlm3.skills skill_factory/skills --seeds 5 --first-seed 100 --tasks eucentric_height
```
**Pass:** abs(height error) < 0.5 µm at the end, on every seed; run time well under 300 s.
**How the operator checks it:** the bench table (start_um, end_um per seed) and the factory's check plot (start vs
end height error per seed, with the ±0.5 µm band).

## 3. Context
Operator's method (operator's choice, "b"): **set the objective to eucentric focus, then focus the image with stage
Z, not with the objective.** At eucentric focus the specimen is in focus exactly when it sits at the eucentric
height, so the Z that focuses the image is the answer. Coarse first at a magnification where a large height error
still leaves a usable image, then finer at higher magnification.

## 4. Input
Starting state from the bench: Au on holey carbon, about 100 kx, tilt 0, objective at eucentric focus, height error
unknown. The README says 2–15 µm; on the factory's development seeds 1–5 the starts were 18–45 µm (either sign).

## 5. Parameters
**Procedure:** (1) set the objective to eucentric focus: `m.optics.focusing.tem.focus = 0.0` (checked on the twin:
afterwards the image defocus equals the height error to within 3 nm). (2) Find the Z of best focus coarsely over the whole possible range at the lowest magnification that still shows
the specimen (on this twin about 46 kx, see below), then refine at higher magnification over a narrow range. (3) Move
Z there; leave the objective at eucentric focus; return the magnification to its start value.
**Measured on the twin (factory's own checks, 512 px, 0.2 s unless stated; facts, not code):**
- The bench leaves C2 intensity at 0.457, near crossover. At 7.3–15 kx the beam is then a small spot (1–3 % of the
  frame lit); spread (intensity 0.25 or 0.75) the field is lit but shows no specimen detail at 7.3–15 kx (the Au
  particles are smaller than a pixel). Below about 46 kx there is nothing to focus on with this specimen.
- At 46 kx and 98 kx (C2 as left by the bench) the Au particles show Fresnel rings when the height error is tens of
  µm; the contrast falls towards focus and reaches the noise level near it. **Best focus is a broad contrast
  minimum, not a sharpness peak.** A band-pass contrast (frame smoothed by 1.5 px minus smoothed by 12 px, std ÷
  mean) scanned over the full range at 46 kx in 5 µm steps had its lowest point 0.2, 0.7 and 3.4 µm from the true
  height on seeds 1, 4 and 2. The bottom is flat over several µm: take the centre from both flanks, not the single
  lowest point, then refine.
- **Dose matters.** In the bench's eucentric state 0.2 s frames at 190 kx hold about 25 counts per pixel: shot noise
  hides the focus signal (contrast curves flat to 1–6 % over ±4 µm). At 1 s and 190 kx, or 0.5 s and 98 kx, defocused
  Au particles show clear rings at ±2 µm, and none at focus. The particles also shift sideways with defocus (the
  bench randomises beam tilt), so do not compare particle positions between frames.
- **A sharper measure:** the 99.9th percentile of |band-pass| ÷ mean (band-pass as above, 16 px border cropped) rose
  2.3–4× at ±3 µm from focus, against 1.2–1.6× for the band-pass std. Its minimum lay at true focus on seeds 1, 2 and 4
  at 98 kx/0.5 s and 190 kx/1 s (0.5 µm grid).
- **Equivalent way to measure the height error:** from eucentric focus, the objective defocus d (µm) that brings the
  image into focus equals minus the height error, so the eucentric Z is the current Z + d. A full procedure built this
  way was checked by the factory on seeds 1–5 from the bench start, 5/5, end errors 0.11–0.27 µm, 22–25 s:
  coarse = objective scan −30…+30 µm in 3 µm steps at 46 kx, 0.1 s, repeated at Z−25 µm and Z+25 µm (covers ±55 µm),
  least-squares parabola through the 7 points around the lowest one, move Z → error 0.07–1.3 µm; fine = objective
  scan −5…+5 µm in 0.5 µm steps at 98 kx, 0.5 s, same fit, move Z; objective back to eucentric focus. Z is the only
  thing that is corrected; the objective is only used to measure.
- **The contrast minimum is not exactly at focus.** On a ±5 µm, 0.5 µm-step scan at 98 kx/0.5 s taken at the true
  height (seeds 1–5, 50, 104), a parabola through the 7 points around the lowest one put focus +0.11 µm (sd 0.07,
  worst 0.22) on the overfocus side; the 99.9-percentile curve's minimum itself lies there. The midpoint of the two
  flanks, where the curve crosses its minimum + 30 % of (lower end value − minimum), interpolated between points,
  was unbiased: mean +0.05 µm, sd 0.06, worst 0.16. (The 50 % level was worse: sd 0.15.) Lens hysteresis is not the
  cause: the true defocus followed the setpoint within 3 nm in either scan direction.
- The factory's first accepted skill (parabola fit, then tuned to a 0.75 µm step and 0.35 s) passed dev 5/5 and
  held-out 5/5, but ended +0.59 µm off on one of five unseen seeds: the bias above plus the coarser step.
- The accepted `tem_autofocus` skill (0.2 s, 190–200 kx) FAILED as a fine step in this state: from errors of 0.3–4 µm
  it ended 0.1–6 µm off, either sign (too little dose, see above). Do not rely on it here.
- The objective's range is ±30 µm.
**Allowed:** stage Z, magnification, focus/defocus (objective, to measure; it must end at eucentric focus), exposure,
image size. Tilt only if needed; stage x/y only to find specimen (not a hole), then back to the start. **Never touch:** HT, gun, apertures, condenser stigmators and alignments.
**When it fails:** if no focus is found in the range, widen it once; never leave Z farther from its start than the
largest possible error (50 µm); return a dict with the measured height and warnings.

## 6. Examples
Known answers (bench, development seeds, start height error in µm; target end |error| < 0.5 µm):
seed 1: +44.84, seed 2: −18.42, seed 3: +31.58, seed 4: −35.72, seed 5: −21.88.
