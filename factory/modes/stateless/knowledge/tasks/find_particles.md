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
