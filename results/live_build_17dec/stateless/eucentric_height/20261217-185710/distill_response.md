```general
- (General lessons, curated from development runs on the Titan twin and updated by task runs. Measurements in a run override them.)
- Frame cost: one BM_CETA frame took ~0.5-1 s in recent runs and 1.5-4 s in earlier ones (server load). Compare versions by frame count, not seconds.
  - 128-512 px requests cost the same (128/256 px still return 512x512), as do exposures of 0.02-0.5 s. 1024 px is slower.
  - Lens, aperture, stage and read calls cost ~0.02-0.07 s each; trimming them gains nothing measurable.
- CPU can dominate: blur with large sigmas on binned images, cache FFTs and kernels, avoid repeated full-frame filter banks. Print elapsed time per frame.
- Frame economy (11->5, 12->2, 5->1, 4->2 frames on different tasks, every normal seed passing):
  - Every frame must carry new information. Reuse the first frame as one end of a measured pair.
  - Instrument properties (lens crossover, Jacobian scale/rotation, shift directions, estimator bias) are the same on every seed. Use them as defaults, check them in the run, and do the full calibration only when a check fails.
  - Ladder: full calibration with logging -> defaults + one correction + verification -> one-shot. If the task lessons hold a proven one-shot procedure, start there and keep the calibration as fallback.
  - Drop verification frames when ground truth shows the first estimate is well inside the tolerance. A weak-signal check can itself raise false alarms.
- Stress tests start far outside the stated start range (stage Z more than 100 µm off was seen). Build the fallback into the first version: short normal path, strict one-shot gate, then a bounded search. An unused fallback adds no frames to normal runs.
- Fallback design: try the most likely good state first (stage zero, original x/y, default beam, zero tilt). Reset changed settings at each search site, cap the frames, and return to the start value if nothing is confirmed.
- Validity checks: reject only what really biases the estimate (clipped by the frame edge, irregular, nothing lit).
  - An over-strict check is costly: a roundness test that rejected a smooth ellipse sent a good seed into search and calibration.
  - Use two levels: "usable" (go on, verify) and "regular" (one-shot allowed). Set limits with margin around the logged values.
- Dark frames need an absolute count check. A lit fraction relative to the frame's own level reads 1.00 on pure camera noise. Unlit: mean ~3 counts; lit at ~100 kx, default beam: ~1e5 counts. Leave a dark site after one frame.
- Feedback strategy:
  - Training stops at the first failed seed. Return rejection reasons, alternative estimates and a one-line summary per search site in the dict; long logs get cut.
  - Once a version passes, change one thing per version. If a metric does not react to a component, stop tuning it and test another hypothesis.
  - Score = success/(1+t/300): at ~2 s it is already ~0.993, so further speed work gains nothing meaningful. Stop once training, holdout and stress all pass.
- Error budget: true offset = final readback minus final metric. Compare with every logged estimate for bias and spread. Accept a one-shot step when the residual is <= half the tolerance.
- Signs: take them from a measured instrument direction. Never fill in a failed axis by assuming det = +1; mirrored camera mappings are possible. A symmetric +S/-S pair cancels a constant bias ((E+ - E-)/2).
- Illumination (default intensity ~0.457): fills the field at ~80-100 kx, lights ~37 % of the field width at ~20 kx and ~2 % at ~7 kx (lit disc ~1.1 µm). Restrict statistics to the lit disc. Spreading the beam lowers the dose.
- Lit-disc centroid: smooth (sigma ~1.5 px), threshold at ~40 % of the disc's median level above background, open, largest component, fill holes, take the mask mean. This beat the convex-hull centroid; use mask-hull agreement as a quality check. A smooth elliptical beam (near crossover) still has a valid centroid.
- Pixel size: metadata matches stage-step calibration within ~0.1 %. Trust the scale; measure only rotation/sign.
- Phase correlation (dense texture, 512 px): smooth sigma 1, flat-field by sigma-24 blur, Hann window, whitened cross-power with Gaussian low-pass (0.15 cycles/px), parabolic peak. PSR: noise ~6-9, good 150-600.
- Confident but false small shifts: the specimen left the field, the shift wrapped round, or a static beam edge dominates (shift 0.00 with PSR ~250 was seen). Keep shifts below ~0.4 field. If the shift direction is known, judge by direction as well as PSR, never by the highest PSR alone.
- Sparse particles on shot noise: whitened phase correlation fails (PSR ~8). Correlate particle maps (z > ~3.5σ, clipped, blurred 1.5 px), normalised by valid-mask overlap, in an annulus around the expected shift. Accept z > 7-8 and peak/second > 1.2-1.3; least-squares 2x2 over the stage steps. Blind rotation+scale searches are ambiguous.
- Particle blobs carry Fresnel fringes and are thin and irregular. Splitting them overcounts by 30-110 %; one detection per hysteresis blob was accurate to ~1-3 %.
- Stage: one `absolute_move(StagePosition(...))` can set several axes (x+y, z+a). Read back after each move. Backlash exists unless the task says otherwise.
- Apertures are set exactly; defocus showed no history effect. Other settings show ~3e-3-5e-3 of the half-field: approach each from the same side.
- Iterative corrections: limit the step, compare the response with the prediction, return to the last good position if it is off. Restore every changed setting that is not the task's result in `finally`.
```

```task
- Status: solved. The best version passed all training, holdout and stress starts. Normal path: 2 frames, ~2 s, residual 0.003-0.06 µm (tolerance 0.5 µm). Start from this procedure; more speed work gains nothing.
- Metric relation: eucentricZ_um = true start error + (z_final - z_start) in µm. A specimen above eucentric (positive error) needs a negative Z move.
- Normal path:
  1. Read the stage. Set tilt to 0 if it is not already. Stay at the start magnification (~100 kx, ~1.2 nm/px, field ~0.6 µm), where the default beam fills the field.
  2. Take frame F0 at tilt 0 (512 px, 0.1 s). Check absolute counts (dark if the bright level is < ~30), lit fraction and clipping.
  3. Choose the tilt step with sin a = 0.4 x field / 30 µm (~0.47°). A 15 µm error then shifts the image ~100 px.
  4. Tilt to +a, read the real tilt back, take F1. Phase-correlate (shift of F1 relative to F0).
  5. |dz| = |shift| x pix / (sin a1_read - sin a0_read). No scale factor is needed.
  6. Sign: the (row, col) shift of the +tilt frame vs the 0-tilt frame, for a specimen above eucentric, is along (0.103, -0.995). Every good reading matched with |cos| > 0.9999. Signed h = sign of the projection x |dz|.
  7. One-shot gate: PSR >= 40 (seen 176-612), |cos| > 0.98, 1.5 µm <= |h| <= 22 µm. Then one `absolute_move(StagePosition(z=z0 - h, a=0))` and a readback. Repeat Z only if it missed by > 50 nm.
- Stress starts can be ~125-143 µm from eucentric. The 0.47° step then moves the image ~1.0-1.2 µm, more than the field: no overlap, PSR 6-9. Moving x/y cannot fix this.
- Far from the normal height the frames can also be completely dark (~3 counts). Light came back at stage z = 0, and eucentric height lies within ~15 µm of stage z = 0 by the task definition. Going there first is the best recovery.
- Fallback used by the best version (the whole chain passed stress; the contribution of each part was not isolated):
  1. Frame dark: leave this height after one frame.
  2. Not dark but gate failed: coarse pair with a ~0.056° step (covers ~±250 µm), 0.5 s exposure, with extra correlation bands: one masks the beam edge and searches only along the known tilt direction without zero shift, one is low-frequency for blurred views.
  3. Use any non-one-shot estimate only to land 10 µm above the estimated eucentric height, where contrast is strong. A normal pair there must read about +10 µm, which confirms size and sign. Then make the final move. If not confirmed, try the opposite sign or land below.
  4. Otherwise search: stage z = 0 at the original x/y, beam and zero tilt; then 10 µm offsets, x/y moves of ±1.5 µm, then wider Z steps. Cap the frames.
  5. Spread the beam only if the field is nearly unlit or a reading has failed, and reset it at every site. Retake clipped frames with a shorter exposure.
  6. If nothing is confirmed, return Z to the start value. Always end at tilt 0.
- Near eucentric the contrast is weak (PSR 8-31), so measure with the specimen ~5-15 µm away, not at the final height.
- Failed approaches, with reasons:
  - Sign check or verification frames near the final height: they cost 1-2 frames and are unreliable. One check gave a false "wrong sign" score, and sub-pixel "fixes" doubled the error (0.03 -> 0.14 µm).
  - Sign from a trial Z step of about |h|: at ~30 µm error the pair reading was rotated ~90° and the wrong size, so the sign flipped.
  - A refinement pair at a large tilt (3.45°): with ~20 µm error the specimen left the field and the correlation locked on a static feature (~0 shift).
  - Choosing the reading with the highest PSR: the static beam edge gave shift (0, 0) with PSR ~250. Require the known tilt direction as well.
  - A lit fraction relative to the frame's own level: it read 1.00 on dark frames, and 30+ frames were spent correlating noise.
  - Measuring at ~7 kx for a wider field: the beam lit ~2 %, and spreading it gave noise-only frames. Use a smaller tilt instead of a lower magnification.
- Two frames is the floor: the height error shows only as an image shift between two tilts. One frame cannot give it (defocus zero is arbitrary, features differ per start).
```