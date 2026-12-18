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
