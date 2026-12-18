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
