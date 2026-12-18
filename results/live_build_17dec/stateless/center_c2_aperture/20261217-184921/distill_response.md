```general
- (General lessons, curated from development runs on the Titan twin and updated by task runs. Measurements in a run override them.)
- Frame cost: one BM_CETA frame took ~0.5-0.6 s in the latest run and 1.5-4 s in earlier ones (server load). Compare versions by frame count, not seconds.
  - 128-512 px requests cost the same (128/256 px still return 512x512), as do exposures of 0.02-0.5 s. 1024 px is slower.
  - Lens, aperture, stage and read calls cost ~0.02-0.07 s each; trimming them gains nothing measurable.
- CPU can dominate: blur with large sigmas on binned images, cache FFT kernels, avoid repeated full-frame filter banks. Print elapsed time per frame.
- Frame economy (11->5, 12->2, 5->1, 4->2 frames on different tasks, every seed passing):
  - Every frame must carry new information. Reuse the first frame as one end of a measured pair.
  - Instrument properties (lens crossover, Jacobian scale/rotation, shift directions, estimator bias) are the same on every seed. Use them as defaults, check them in the run, and do the full calibration only when a check fails.
  - Ladder: full calibration with logging -> defaults + one correction + verification -> one-shot. If the task lessons already hold a proven one-shot procedure, start there and keep the calibration as fallback.
  - Drop verification frames when ground truth shows the first estimate is well inside the tolerance.
- Validity checks: reject only what really biases the estimate (clipped by the frame edge, irregular, nothing lit).
  - An over-strict check is costly: a roundness test that rejected a smooth ellipse sent a good seed into search and calibration.
  - Use two levels: "usable" (go on, verify) and "regular" (one-shot allowed). Set limits with margin around the logged values.
- Feedback strategy:
  - Training stops at the first failed seed, so a failing skill only gets feedback on that seed.
  - Put rejection reasons and alternative estimates (e.g. two centroid definitions) in the returned dict; printed lines may not all reach the feedback. Comparing them with the truth gives the fix in one iteration.
  - Once a version passes, change one thing per version. If a metric does not react to a component, stop tuning it and A/B-test another hypothesis.
  - Score = success/(1+t/300): at ~1.5 s it is already ~0.995, so further speed work cannot gain a meaningful amount. Stop there.
- Error budget: true offset = final readback minus final metric. Compare with every logged estimate for bias and spread. Accept a one-shot step when the residual is <= half the tolerance.
- Signs: take them from a measured instrument direction. Never fill in a failed axis by assuming det = +1; mirrored camera mappings are possible. A symmetric +S/-S pair cancels a constant bias ((E+ - E-)/2).
- Illumination (default intensity ~0.457): fills the field at ~80-100 kx, lights ~37 % of the field width at ~20 kx and ~2 % at ~7 kx (lit disc ~1.1 µm). Check the lit fraction first and restrict statistics to the lit disc. Spreading the beam lowers the dose.
- Lit-disc centroid: smooth (sigma ~1.5 px), threshold at ~40 % of the disc's median level above background, open, largest component, fill holes, take the mask mean. This beat the convex-hull centroid; use mask-hull agreement as a quality check.
- A strongly converged beam can look elliptical (probably astigmatism near crossover). The centroid of a smooth ellipse is still valid.
- Pixel size: metadata matches stage-step calibration within ~0.1 %. Trust the scale; measure only rotation/sign.
- Phase correlation (dense texture, 512 px): smooth sigma 1, flat-field by sigma-24 blur, Hann window, whitened cross-power with Gaussian low-pass (0.15 cycles/px), parabolic peak. PSR: noise ~6-7, good 150-300.
- Sparse particles on shot noise: whitened phase correlation fails (PSR ~8). Correlate particle maps (z > ~3.5σ, clipped, blurred 1.5 px), normalised by valid-mask overlap, in an annulus around the expected shift. Accept z > 7-8 and peak/second > 1.2-1.3; least-squares 2x2 over the stage steps. Blind rotation+scale searches are ambiguous.
- Confident but false small shifts: the specimen left the field, a static beam-disc edge dominates, or the shift wrapped round. Keep shifts below ~0.4 field.
- Stage: `absolute_move(StagePosition(x=, y=))` moves both axes in one call. Read back after each move. Backlash exists unless the task says otherwise.
- Apertures are set exactly; defocus showed no history effect. Other settings show ~3e-3-5e-3 of the half-field: approach each from the same side.
- Particle blobs carry Fresnel fringes and are thin and irregular. Splitting them overcounts by 30-110 %; one detection per hysteresis blob was accurate to ~1-3 %.
- Iterative corrections: limit the step, compare the response with the prediction, return to the last good position if it is off. Restore every changed setting that is not the task's result in `finally`.
```

```task
- Status: solved in two separate factory runs. The 2-frame one-shot skill passes all train and holdout seeds: ~1.2 s at ~0.55 s/frame (~6.5 s under heavier server load), mean final metric ~0.001 vs tolerance 0.01.
- Start the next run directly with the one-shot procedure below. The score is then ~0.995; more tuning gained only ~0.1 s and stayed below the factory's improvement threshold.
- Signal: D = centroid(spread disc) - centroid(converged disc), in half-field widths (hw), y up.
  - D is linear in the C2 aperture offset and zero at the centred aperture. The "slight" column misalignment did not bias it.
  - Two frames are the minimum: one intensity cannot separate beam position from aperture offset.
- Instrument properties (same on all seeds; ~20 kx, default spot size, BM_CETA 512 px):
  - Converged disc r ≈ 0.12 hw at intensity 0.4723; spread disc r ≈ 0.6 hw, inside the field, at 0.4440. Lowering the intensity spreads the beam in this range.
  - Jacobian dD/d(aperture) ≈ diag(-0.00656, -0.00656) hw/µm for this pair (runs gave -0.00655 to -0.00659). Off-diagonal < 1.5 %, no rotation.
  - J scales with the intensity difference of the pair: ≈ 0.232 hw/µm per unit of intensity (pair 0.4440/0.4650 measured 0.00489). Its sign flips if the order of the two discs is swapped.
  - Hidden metric ≈ 0.05 per µm of aperture offset, so the tolerance is ≈ 0.2 µm ≈ 0.0013 hw (~0.34 px) of D.
  - All seeds so far needed a correction below 8 µm.
- Centroid choice matters at this tolerance:
  - Use the centroid of the filled threshold mask. The convex-hull centroid underestimated D and left first-step residuals of ~0.05-0.1 µm.
  - Keep the hull centroid only as a cross-check (mask-hull difference in D < 0.001 hw).
- The converged disc can be a smooth ellipse (bounding-box aspect ~0.75-0.82 seen, solidity ~0.98). Its centroid is fine: the one-shot residual was ~0.02 µm.
  - A strict roundness test was the likely reason the first version of the latest run rejected a good converged frame and fell into the slow fallback.
  - Aspect 0.60-1.67 with solidity >= 0.97 counted as regular in a version that passed all seeds.
- Procedure that works:
  1. Read the intensity I0, the magnification and the C2 position once.
  2. Take the converged frame (0.4723) and the spread frame (0.4440). Approach each from the same side (write I - 0.004, then I). Compute D from the mask centroids.
  3. One-shot conditions: magnification 16-25 kx; radii 0.05-0.22 and 0.48-0.74 hw; discs clear of the frame edge; smooth shape as above; mask-hull agreement; step < 8 µm.
  4. Apply Δa = -J⁻¹·D with the default J, restore I0 and stop.
  5. If the discs are usable but a one-shot condition fails: apply the step (limited to 15 µm), measure a second pair, Broyden-update J, then apply a final blind step once the estimate is < 0.5 µm (4 frames, confirmed).
  6. If the defaults do not apply: scan intensities (I0, 0.4723, 0.4440, 0.4650, 0.4500, ...) for two complete discs >= 0.02 apart, calibrate J with one 3 µm probe per axis, then iterate.
- Fallback status: intensity scan plus probe calibration was triggered once and passed, but is much slower. Lowering the magnification, steps > 8 µm and the revert-to-last-good path have not been needed (unconfirmed).
- A one-shot step from a substitute intensity pair with a merely scaled default J was ~0.25 µm off, more than the tolerance. With any pair other than 0.4723/0.4440, calibrate or verify.
- What did not help: trimming non-frame calls, and a verification pair on regular discs (it only confirmed the first step).
- If the camera, magnification or instrument differs, re-measure J and the two intensities with the full calibration (10-12 frames), then go back to one-shot.
```