```general
- (General lessons, curated from development runs on the Titan twin and updated by task runs. Measurements in a run override them.)
- Static checker: `setattr` is rejected, also inside lambdas. Restore settings in `finally` with plain attribute assignments, each in its own `try/except`.
- Frame cost (compare versions by frame count, not seconds): a 512 px BM_CETA frame took ~0.5-1 s in some runs and 1.5-4 s in others (server load); a 2048 px frame ~3.4 s.
  - 128-512 px requests cost the same (128/256 px still return 512x512); 1024 px is slower.
  - Nominal exposure up to ~2 s adds no visible run time, so use it for weak contrast. Cut it if >0.5 % of lit pixels sit at the frame maximum.
  - Lens, aperture, stage and read calls cost ~0.02-0.07 s each; trimming them gains nothing measurable.
- CPU can dominate (~5-6 s per run for 4-5 frames of 2048 px with segmentation and FFTs): filter on binned images, cache FFTs and kernels, avoid repeated full-frame filter banks. Report camera and other time separately.
- Frame economy (15->5, 12->2, 9->4-5 frames on different tasks):
  - Every frame must carry new information. Reuse the first frame as a tile, illumination check or one end of a measured pair. An L of three overlapping tiles gives data and orientation calibration at once.
  - Instrument properties (lens slopes, crossover, camera rotation/mirror, centre offsets between magnifications, estimator bias) are the same on every seed. Log them, then use them as defaults, check them in the run, and calibrate fully only when a check fails.
  - Ladder: full calibration with logging -> defaults + one correction + verification -> one-shot. If the task lessons hold a proven procedure, start there and keep the calibration as fallback.
  - Drop verification frames when ground truth shows the first estimate is well inside the tolerance.
- Fast path + proven fallback: use a strict in-run check and return the rejection reason. Judge it by mean time over all seeds, since a rejection costs its own frames plus the fallback. On small samples (~10 objects) scale the limits to the sample size.
- Stress tests can start far outside the stated range (stage Z more than 100 µm off was seen). Build a bounded search into the first version; unused, it adds no frames.
- Fallback search: try the most likely good state first (stage zero, original x/y, default beam, zero tilt). Reset changed settings at each site, cap the frames, return to the start value if nothing is confirmed.
- Validity checks: reject only what really biases the estimate. Use two levels, "usable" (go on, verify) and "regular" (one-shot allowed), with margin around logged values.
- Dark frames need an absolute count check; a relative lit fraction reads 1.00 on pure noise. Unlit: mean ~3 counts; lit at ~100 kx, default beam: ~1e5 counts.
- Feedback strategy:
  - Training stops at the first failed seed and long output gets cut. Put a one-line `summary` first in the returned dict (parameters, frames, times, calibration, offsets, rejection reasons, counts with each filter varied) and long lists last.
  - Comparing the alternative counts with the true count shows which filter or size definition is wrong. If counts agree but matches are missing, suspect a position offset instead.
  - Compare the returned last frame by eye with the detections; it showed merged objects and false ones.
  - Once a version passes, change one thing per version, speed changes included. A bundle of three speed-ups lost a holdout seed, and the cause could not be isolated.
  - Passing training does not prove the holdout: 3/3 training with 2/3 holdout occurred three times in one run. Check that every parameter class and code branch has been exercised; treat unlogged branches as untested.
  - Score = success/(1+t/300): ~21 s gives 0.934, ~11 s 0.965, ~7 s 0.978, ~2 s 0.993. Stop once everything passes and the remaining gain is small; one lost seed costs far more.
- Error budget: true offset = final readback minus final metric. Compare with every logged estimate for bias and spread. Accept a one-shot step when the residual is <= half the tolerance.
- Orientation: BM_CETA-to-stage is mirrored (det -1), rotation ~84° (83.8° at 14 kx, ~84° at 50-80 kx). Take signs from a measured direction, never assume det = +1. A symmetric +S/-S pair cancels a constant bias.
- Pixel size: metadata matches stage calibration within ~0.1 %. Trust the scale; measure only rotation/mirror.
- Image centre: it moves by some nm between magnifications (~10 nm between 14 kx and 20 kx), and defocus with residual beam tilt shifts the image by a few nm. Correct both when positions must be good to ~10 nm.
- Illumination (default intensity ~0.457): lit disc ~1.1 µm across; fills the field at ~80-100 kx, ~37 % of the field width at ~20 kx. Restrict statistics to the lit disc. Lowering intensity from the default widens the beam (lit radius ~26 µm per unit, less for larger steps). 0.70 also spreads it enough for fields of several µm. Raise exposure with the area.
- Lit-disc centroid: smooth (sigma ~1.5 px), threshold at ~40 % of the disc's median level above background, open, largest component, fill holes, mask mean. Better than the convex hull.
- Phase correlation (dense texture, 512 px): smooth sigma 1, flat-field by sigma-24 blur, Hann window, whitened cross-power with Gaussian low-pass (0.15 cycles/px), parabolic peak. PSR: noise ~6-9, good 150-600. Keep shifts below ~0.4 field; a static beam edge or lost specimen gives confident false shifts, so check the direction too.
- Sparse particles: whitened phase correlation fails. Correlate clipped, blurred, overlap-normalised particle maps in an annulus around the expected shift (accept z > 7, peak/second > 1.15-1.2), then refine the matrix by least squares on particles matched in the tile overlaps.
- Small-object detection: a grey closing as background merges neighbouring fringed particles; a block-median background with a wide median filter does not. Film-hole edges mimic strings of particles and need an explicit line test.
- Stage: one `absolute_move(StagePosition(...))` can set several axes. Read back after each move. Backlash exists unless the task says otherwise.
- Apertures are set exactly; defocus showed no history effect. Other settings show ~3e-3-5e-3 of the half-field: approach each from the same side.
- Iterative corrections: limit the step, compare the response with the prediction, return to the last good position if it is off. Restore every changed setting that is not the task's result.
```

```task
- Status: the best version passed 3/3 training and 3/3 holdout at ~21 s (4-5 frames of 2048 px), score ~0.93. Training F1 was 0.81-0.97 against the limit of 0.6. Start from this procedure.
- Procedure that worked:
  1. Read the stage, magnification, intensity and defocus. Set defocus to start -16 µm and C2 intensity to 0.70.
  2. Magnification: ~14000x (2.14 nm/px at 2048 px, field ~4.38 µm) for needles at any size and for round particles with min < 30 nm. Use ~8300x (one picture holds the box) only for round particles with min >= 30 nm.
  3. Use 2048 px frames at exposure 1.0. The first tile doubles as the illumination check; probe other intensities (±0.06) only if its lit fraction is < 0.97.
  4. At 14000x use four tiles with centres at about ±1096 nm in x and y. The first three form an L and give the image-to-stage matrix by particle-map correlation. Add tiles only while > 6 % of the box is uncovered.
  5. Segment each tile: block-median flat field, hysteresis threshold (~3 and 6 sigma), fill closed outlines, re-threshold each particle at ~0.4 of its own depth. Area gives the diameter, second moments the aspect ratio.
  6. Split only clearly concave blobs (solidity < 0.90). In needle mode keep straight blobs of uniform width whole, because pixel steps on thin diagonal needles can look like necks.
  7. Refine the matrix by least squares on particles seen in two tiles. Apply the defocus and centre offsets, then merge the tiles (median per particle) and drop detections missing from most tiles that should show them.
  8. Filter by size and aspect, return stage start + offset in nm, and restore all settings.
- Size definition (the largest single error found):
  - Needles: use the diameter of the sphere of equal volume, (1.5 · W² · L)^(1/3). Projected-area diameter overestimates long needles, pushes them above the maximum and gave only ~58 % recall at ~97 % precision.
  - With the volume measure the selected counts agreed with the true counts within ~1 %. Extra slack (10 %) at the upper limit added ~10 % more needles, probably mostly false; use none.
  - Round particles: the projected-area diameter with no bias correction works (count within ~1 %, ~97 % matched).
- Aspect limits: a measured minimum of 2.5 for needles (nominal 3.0) was used in the passing versions, as blur lowers the measured ratio. For round particles only the upper limit is applied, as measured values cannot fall below 1.
- Position offsets matter because the tolerance is half the particle size + 5 nm, i.e. only ~10 nm for the 10 nm class and ~15 nm from 20 nm up:
  - Image centre between 14000x and the 20000x start magnification: add (-7.5, -6.7) nm in stage x, y to positions measured at 14000x. It was constant within 0.1 nm on all seeds measured, so no frame is needed for it.
  - For any other magnification pair, including 8300x, the offset was never logged. Measure it with one frame at the start magnification, matching particles to the last tile.
  - Defocus displacement (-16 µm to focus) is at most ~6 nm. Measure it with one extra frame at -8 µm for the 10 nm class; skip it from 20 nm up.
  - Symptom of a missing offset: the count is right, but ~15-20 % of small particles do not match. Adding the centre offset and removing the needle slack together took the holdout from 2/3 to 3/3.
- Orientation at 14000x: 83.79°, mirrored (det -1), the same on every seed seen. It serves as a check or default, but the L of tiles gives it at no extra frame cost.
- Tile centres at ±889 nm leave the box corners open because the picture is rotated ~84° against the stage, which forced two extra tiles. ±1096 nm leaves only a few percent open. Dropping the fourth tile would leave ~10 % unsearched (estimate, not tried).
- Failed speed-up: a 3-4 frame version (~16 s) fell to 2/3 on the holdout. It bundled the changes below, and the culprit was not identified. Treat each as unsafe until tested alone:
  - taking the fourth tile at -8 µm, so that it also served as the defocus pair (10 nm class);
  - one calibration step instead of two at 8300x, with the start-magnification frame at 1024 px;
  - skipping the convex-hull test for compact blobs and using cheaper medians in the merge.
- The possible gain from that version was only ~0.015 in score, so the 4-5 frame version is close to the practical optimum. If trying again, change one item at a time, starting with pure CPU savings (unconfirmed).
- The 8300x branch (round, min 40 nm) has no visible log. Its accuracy and centre offset are unconfirmed; return its summary and check it first if a holdout seed fails.
- Return the summary string first and `positions_nm` last, since the long position list otherwise cuts off the diagnostics.
```