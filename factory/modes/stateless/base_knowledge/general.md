- (Built-in general lessons shipped with the factory, curated from the development runs of 2026-12-16 on the
  Titan twin. Task-independent; measurements in a run override them.)
- Frame cost: one BM_CETA camera frame takes about 1.5-2.5 s on the twin (up to ~4 s when the machine is busy).
  Size and exposure do not change it: 128 and 256 px requests still return 512x512 frames in the same time, and
  exposure 0.02-0.1 s costs the same; only 1024 px is slower (~3.5 s). Everything else (setting lenses, apertures,
  reading values) is ~0.02-0.07 s per call. Run time is therefore almost exactly frames x ~1.7 s; the score
  (success / (1 + seconds/300)) rewards fewer frames, never cheaper frames.
- Frame economy (measured on the first task: a working 11-frame skill was cut to 5 frames, 10/10 seeds, 2x faster):
  - Every frame must carry new information. Before keeping a frame that only guards against something (drift,
    a re-calibration), check in the logs whether that thing is ever large enough to matter.
  - Quantities that come out the same on every seed (instrument properties such as a lens crossover, slope or a
    Jacobian, as opposed to the seed's misalignment) can be built in as defaults and checked cheaply in the run,
    with the full measurement kept only as a fallback when the check disagrees.
  - Reuse the frames you already have: the first frame of a run often already fixes a quantity you would
    otherwise measure separately.
  - Convergence target: one measured correction plus one blind final step is often enough when the model is
    linear and the defaults are good.
- Mechanism positions such as `aperture_mechanisms.<name>.position` (Point in metres) are set exactly; no backlash
  was seen on the aperture.
- Noise vs drift: consecutive frames in one sweep agree to ~1e-4-3e-4 of the field half-width (hw), but frames at
  identical settings taken at different times or after different setting histories differ by ~3e-3-5e-3 hw. This
  is drift or hysteresis, not shot noise.
- Consequence for any differential measurement (signal = image at setting B minus image at setting A): a fixed
  measurement order (always A then B) turns drift or hysteresis into a constant bias. The controller then converges
  cleanly (tiny fit residual) to the wrong point. This was the hardest problem of the first task and cost 4-8
  iterations to find from scratch.
- Fixes that worked (confirmed on 17 seeds):
  - Approach every lens setting from the same side (e.g. write value + small offset, then the value), so the
    history is identical in every frame. This was the fix that mattered: with it, A1 and A2 of an A-B-A sequence
    agreed to ~1e-5 hw within a run (drift over a few seconds is negligible), and plain A-B pairs then worked
    equally well on 10 fresh seeds with fewer frames.
  - Symmetric A-B-A sequences (signal = f(B) - mean(f(A1), f(A2))) cancel linear drift and A2 - A1 reports it.
    Use them only if A2 - A1 is actually comparable to the signal; otherwise they cost a frame for nothing.
  - Cache the last written value and skip redundant writes.
- If the error stops shrinking across versions, suspect the measurement (order, drift, history, lever arm, image
  artefacts) before the controller or the image-analysis details. A better edge model (circle fit instead of a mask
  centroid) did not help when the real cause was drift.
- Robust lit-region analysis (beam disc or bright feature):
  - Gaussian-smooth the frame (sigma ~1) and take the background as the 1st percentile.
  - Set the plateau as the median of the >50 % region and the threshold at 15-20 % of the plateau.
  - Keep the largest blob and fill its holes.
  - Reject the frame if nothing is visible (max - bg < 0.5 max), the blob touches the edge, or it covers > 97 % of
    the frame. A clipped region biases the centroid.
  - Report positions in hw units with y up (x right, field -1..1).
- Jacobians: do not assume a sign or scale you have not measured. Either calibrate at run time from probe steps,
  or, if the logs show it is the same on every seed, use it as a default and calibrate only when a step
  makes poor progress. Refine with Broyden rank-1 updates after each real move (only for moves well above the
  noise), limit each step, keep the best point, and revert with a halved step limit on failure or worsening.
- When the estimated residual is far below the success tolerance, a final step without re-measuring saves a full
  measurement.
- Restore any beam settings you changed (e.g. intensity) at the end.
- Print measured values for each frame and iteration; the log is the main source of diagnosis.
