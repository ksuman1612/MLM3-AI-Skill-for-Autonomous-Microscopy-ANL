```general
- (Built-in general lessons, curated from development runs on the Titan twin and updated by later task runs.
  Task-independent; measurements in a run override them.)
- Frame cost: one BM_CETA frame takes about 1.5-4 s on the twin, depending on server load.
  - Size and exposure do not change the cost: 128 and 256 px requests still return 512x512 frames in the same time,
    and exposure 0.02-0.1 s costs the same. Only 1024 px is slower.
  - Other calls (lens, aperture, reads) cost ~0.02-0.07 s each. Run time is almost exactly frames x frame time.
  - Removing a few redundant reads or writes gave no measurable gain (run-to-run timing noise is ~1 s).
    Only cutting frames pays.
- Frame economy (confirmed on two tasks, 11 -> 5 frames and 12 -> 2 frames, every seed passing):
  - Every frame must carry new information. Drop guard frames whose effect the logs show is never large enough to matter.
  - Instrument properties come out the same on every seed (lens crossover, intensity pair, Jacobian scale and rotation).
    Build them in as defaults, check them cheaply in the run, and keep the full measurement only as a fallback.
  - Ladder that worked, in 3 versions:
    1. A robust full-calibration version that logs every instrument quantity.
    2. Defaults, one measured correction, a verification and a blind step.
    3. A one-shot correction when the logged error budget allows it.
  - Reuse frames you already have. The first measured pair usually fixes the correction directly.
- Error budget: infer the hidden metric's scale from the logs (metric value vs your own measured offset). Then:
  - convert the success tolerance into your own units;
  - accept a blind final step when the estimated residual (default-model error x step length, plus bias) is ≤ half the tolerance.
- A differential signal with a single setting cannot separate a seed's beam or column misalignment from the quantity
  you want. You need at least two settings (two frames).
- Mechanism positions such as `aperture_mechanisms.<name>.position` (Point, metres) are set exactly; no backlash was seen.
- Noise vs drift and history:
  - Consecutive frames agree to ~1e-4-3e-4 of the field half-width (hw).
  - Frames at identical settings with different timing or setting history differ by ~3e-3-5e-3 hw.
  - A fixed A-then-B order turns this into a constant bias, and the controller converges cleanly to the wrong point.
- Fixes that worked (confirmed on 17+ seeds):
  - Approach every lens setting from the same side: write value - eps, then the value. With identical history,
    A-B pairs are enough.
  - Use symmetric A-B-A sequences only if A2 - A1 is comparable to the signal.
  - Cache the last written value and skip redundant writes.
- If the error stops shrinking across versions, suspect the measurement (order, drift, history, clipping) before the
  controller. A circle fit instead of a mask centroid did not help when drift was the cause.
- Robust lit-region analysis (beam disc or bright feature), confirmed on two tasks:
  - Gaussian-smooth the frame (sigma 1) and take the background as the 1st percentile.
  - Set the plateau as the median of the >50 % region and the threshold at 15-20 % of the plateau.
  - Keep the largest blob and fill its holes.
  - Reject the frame if nothing is visible (max - bg < 0.5 max), the blob touches the edge, or it covers > 97 % of the field.
  - Report positions in hw units with y up.
- Jacobians: never assume a sign or scale you have not measured. Calibrate at run time from probe steps, or use a
  logged default and recalibrate when progress is poor.
  - Refine with Broyden rank-1 updates, only for moves well above the noise.
  - Limit each step, keep the best point, and revert with a halved step limit on worsening.
- Always keep a full-calibration fallback behind any fast default path. Trigger it on an invalid frame, too small a
  radius difference, or poor progress (|D_new| > 0.5 |D_old|).
- Restore changed beam settings (intensity, magnification) in `finally`. Print per-frame measurements; the log is the
  main diagnosis tool.
```

```task
- Status: solved. 2-frame skill (v003/v004), 6/6 seeds, ~6.5 s, final metric 0.0004-0.002 vs tolerance 0.01.
  Run history: v001 full calibration (10-12 frames, 42 s), v002 default + verify (4 frames, 14 s), v003 one-shot (2 frames).
- Signal: D = centroid(spread disc) - centroid(converged disc), in hw units with y up.
  - D is linear in the C2 aperture offset and is zero at the centred aperture.
  - The seed's beam or column misalignment ("slight") did not bias it.
  - One frame cannot work: a single intensity cannot separate the beam-axis position from the aperture offset.
- Instrument properties (same on all seeds, about 20 kx, default spot size, BM_CETA 512 px):
  - Converged disc (r ≈ 0.12 hw) at intensity Is = 0.4723; spread disc (r ≈ 0.6 hw, still inside the field) at Il = 0.4440.
    The spread across seeds is ±0.0004. The default intensity 0.457 lies between them.
  - Lowering the intensity spreads the beam in this range. The radius model is r ≈ g·|I - Ix|.
  - Jacobian dD/d(aperture) ≈ diag(-0.00659, -0.00659) hw/µm. Off-diagonal terms are < 1.5 %, diagonal spread ~2 %.
    There is no rotation and the sign is negative on both axes.
  - Hidden metric ≈ 0.05 per µm of aperture offset, so the tolerance 0.01 ≈ 0.2 µm.
  - Required corrections on all seeds seen were ~6-7 µm.
- Error budget of the one-shot step:
  - The default-Jacobian step error is ≤ ~1.3 % of the step length, plus a ~0.025 µm bias that persists even after
    re-measurement.
  - A step < 8 µm therefore lands at ≤ ~0.1 µm (≤ half the tolerance).
- Procedure that works:
  1. Read I0 and the aperture position once.
  2. Measure the converged disc at Is and the spread disc at Il (same-side approach: write I - 0.004, then I).
     Compute D.
  3. Validity check: both frames ok (not edge, frac < 0.97), and the radius difference is ≥ 0.06 hw.
  4. Newton step Δa = -J_def⁻¹·D. If |Δa| < 8 µm, apply it and stop (2 frames).
  5. If |Δa| ≥ 8 µm, apply it, re-measure the pair, Broyden-update J, then take a blind final step once the estimated
     residual is < 0.5 µm. This path is untested so far (no seed needed it) (unconfirmed).
  6. Fallback (implemented, never triggered on any seed so far):
     - search intensities until a disc is visible, lowering the magnification if needed;
     - measure the radius slope;
     - choose a pair with r ≈ 0.12 and r ≤ 0.6 hw, keeping the predicted spread disc inside 0.88 hw;
     - calibrate J from 2 µm probes (×4 if the response is weak, halved if a frame is invalid);
     - iterate with step limits, Broyden updates and revert-to-best.
  7. Restore the intensity to I0 (a single write).
- v001's full calibration also passed with large margin (error ~0.001). Use it to re-measure the defaults if the
  magnification, camera or instrument differs from the above.
- What did not help: trimming non-frame calls in v004 (6.6 s vs 6.5 s, within timing noise).
  A second measured pair after the first step reduced the error only marginally, because of the persistent bias.
```