# Instrument notes

No notes yet. Add facts you measured about the instrument (not about one task's answer), each with the numbers and how you measured them.

## TEM twin, measured during tem_autofocus (dev seeds 1-5, 190 kx nominal reading for "200 kx", 512 px frames)
- Pixel size 0.609 nm at 190 kx, 512 px (field ~312 nm). Frame time ~0.4-0.5 s for 512 px **independent of
  exposure** (0.05-6 s exposure all ~0.45 s); 1024 px ~2 s. Counts scale linearly with exposure.
- Noise: var/mean ~6-7 (counts per electron ~6.5); power spectrum flat (white) beyond r~200 of 256 -> usable floor.
- Blank / dark frame: mean 3.2 counts regardless of exposure.
- **Start state may be unlit**: C2 `intensity` near crossover (~0.40-0.55, seed-dependent) gives a dark field
  (mean 3.2) - the beam leaves the field; the edge settings give partial/non-uniform lighting. Uniform lighting on
  both sides (e.g. 0.05-0.35 and 0.6-1.0), brightest next to the dark zone (~500-900 counts/s), dim at 1.0
  (~40-70 counts/s). The dark zone shifts by ~0.05 with a 60 um z change. Start intensity seen: 0.457, 0.55.
  `beam_diameter` raises (two-condenser system).
- **Defocus setting is clamped to +-30 um.** True defocus = set defocus + (z - z_eucentric) exactly (1:1, same
  sign: z +10 um -> true +10 um; seeds 2, 5). Start states had the setting at the clamp and the specimen 60-95 um
  from eucentric height (true defocus up to 65 um) on 3 of 5 seeds, though the task says 0.5-3 um.
- Stage z moves are fast (~0.07 s) and the read-back matched the truth. **Moving z shifts the view laterally by
  ~50 nm per um of z** (seed 4: 30 um z -> 1.5 um, 1.05 um in x, y), so z scans pan across holes.
- Lens hysteresis: true-set defocus offset differs by ~6 nm for the first step after a large jump vs later
  small upward steps. Defocus change also shifts the image by ~3.5 nm/um.
- **Beam tilt works**: `m.optics.deflectors.beam_tilt` (Point, rad, starts at 0,0) is settable. Image shift between
  -a and +a tilt = 2a x defocus exactly (3.27 px per um of defocus for a=1 mrad, 0.609 nm px; seed 2), zero shift
  at true focus (within ~40 nm), linear to at least +-40 um; x tilt -> mostly image y, ~6 deg rotation.
  Phase correlation peak-to-noise ~50-140 when structure exists, ~25 at focus, ~6 when lighting fails. Large tilt x
  large eucentric error walks the illuminated area off the field (1 mrad at -20/-40 um failed); 0.1 mrad was fine
  at 65 um.
- Focus metrics (Au on holey carbon, ~1500 counts): band power (r 10-160 of 256) over the noise floor is ~0 within
  +-0.4 um of focus, rises steeply to saturation (~0.8 x floor) by ~1 um, and beyond ~1.5 um is flat/erratic and
  content-dependent (non-monotonic out to 60 um). A featureless field (vacuum in a hole) has the same ~0 value at
  any defocus: check that contrast rises on both sides. High-band ratio (r 80-160 / floor) < 1.05 only within ~0.4 um.
- The contrast-minimum (wall midpoint at 50 % level) sits at true defocus -26 nm (std 9, 16 series on 5 seeds),
  close to the textbook minimum-contrast underfocus 0.44 sqrt(Cs lambda) = 24 nm for Cs 1.2 mm, 200 kV.

## TEM twin, measured during eucentric_height (dev seeds 1-5, "100 kx" = nominal 98 000x, 512 px frames)
- Pixel size 1.195 nm at 98 kx, 512 px (field ~612 nm). 512 px frame ~0.4-0.5 s; stage moves ~0.1 s.
- Start eucentric error on dev seeds: +110.9, +4.4, +78.1, +5.2, -80.8 um (task text says 2-15 um). The error
  changes 1:1 with stage z (z -10 um -> error -10 um, seed 2); true defocus = set defocus + error (seeds 1-5).
- **Stage alpha tilt moves the view by error x (sin a2 - sin a1) along stage y** (truth view_nm, seeds 1-3, to
  <1 %). In the image this is mostly along -x with ~6 deg rotation, 1 px per pixel-size of view shift
  (run-time calibrated |k| x pixel = 0.95-1.01 on 5 seeds). Image shift does not depend on tilt otherwise.
- **Alpha tilt has lost motion on direction reversal**, random 0.4-1.3 mrad per reversal (a 1 mrad reversal can
  produce no motion at all); moves continuing in the same direction land on the command. **The tilt read-back
  equals the true tilt** (checked against the view shift at 110.9 um error, seed 1, to ~10 urad); re-commanding
  the same target after a short move lands on it. Start read-back is not always 0 (-0.55, -0.91 mrad seen).
  Specimen tilt is allowed in this task (not blocked).
- Stage z moves of ~80-110 um shift the view by several um (~50 nm/um) and can change the lighting (seed 5:
  uniform at C2 0.75 before, unlit after an 80 um z move) - re-check lighting after big z moves.
- Start C2 intensity seen 0.6 and 0.35; seeds 2 and 5 started half lit (block uniformity 0.09, 0.04); dark
  zone around 0.4-0.6 (seed 5), 0.45-0.5 (seed 2).
- Phase correlation (Hann window, 512 px, ~1000 counts) between two frames: peak-to-noise 40-70 at |true defocus|
  2-8 um, ~35-48 at 80-110 um, but only **6-14 within ~1 um of true focus** (thin film has no contrast; the shift
  was still right but a hole/vacuum frame also gives 6-8). Measure at a defocus offset (5+ um) when near focus.
  Peak-to-noise drops to ~9 (and the shift is wrong/wrapped) for shifts above ~150 px of 512.
- Method that worked on all 5 seeds plus 2 stress starts (error -290 um, +145 um with unlit start), ~4-16 s:
  tilt pair 0.3 mrad -> |error|; z step of -|error| and a second pair calibrates direction, scale and sign;
  then 15-20 mrad pairs; final |error| <= 0.01 um.

## TEM twin, measured during raster_count (dev seeds 1-5, 20 kx nominal, Au on holey carbon)
- 20 kx: pixel 5.872 nm at 512 px (field 3.0 um), 2.936 nm at 1024, 1.468 nm at 2048 (same field). Truth
  fit of particle centres: true pixel = 0.998 x metadata. **Camera rotation 6.23 deg, no mirror** (seeds 1, 2,
  5, also 2048 px): specimen dx = q(cos r d_row + sin r d_col), dy = q(-sin r d_row + cos r d_col), q = pixel,
  r = 6.23 deg; image row ~ +x, column ~ +y. Content moves opposite to the view (view change = -map(shift)).
- Frame time does not depend on exposure at 1024 px either (~0.85-1.6 s for 1-5 s exposure); 512 px ~0.4 s.
  So use high exposure: C2 0.3 gives ~22 000 counts/s per 512-px pixel at 20 kx.
- Start states: C2 0.457 = dark (crossover); 0.05-0.35 and 0.6-1.0 uniformly lit at 20 kx (0.4, 0.5, 0.55
  partly lit). Start defocus setting varies per run (-30, -17.5, 0, +27, +30 um seen on the same seed);
  eucentric error per seed: 40.5, 5.3, 27.5, 80.3, -81.8 um. Stage tilt is blocked in this task.
- **Au particles are phase-like**: invisible at true focus (|df| < ~3 um), visible as blobs with Fresnel rings
  out of focus (underfocus: dark core + bright ring; overfocus: bright core, rings fragment into false blobs
  beyond ~+25 um). Best counting at |df| 5-25 um, underfocus preferred.
- **Stage x/y moves are inaccurate**: true move ~0.7-1.1 x command, cross-coupling up to ~0.16, ~100 nm
  residuals (seed 1 affine fit). The read-back equals the command. Measure moves by image registration.
- **Defocus shifts the view linearly**, 2-4 nm per um, direction and size seed dependent (seed 1 (-1.97,-1.35),
  seed 2 (3.75,-1.98), seed 5 (-2.49,-3.25) nm/um, from tilt-0 frames at settings -30/+30 um). The bench's
  true stage position equals the start reading + D x true defocus (verified to ~5 nm on 5 seeds), i.e. at true
  focus the start reading is exact.
- **Stage z moves shift the view ~60 nm per um** (seed 4: -40 um -> (-1919,-1466) nm), but the bench's stage
  frame does NOT move with z (the reported hidden offset absorbs the z shift): after a z move, re-anchor at
  start reading + D x new true defocus; do not chain-register across the z move.
- Beam tilt (+-0.5 mrad, deflectors.beam_tilt) at 20 kx: pair shift = 2a x true defocus to within 1-2 %
  (K ratio 0.96-1.02 on 5 seeds), PNR 30-350 for |df| > 10 um, ~7 at |df| ~2.5 um. Error of the true-defocus
  estimate 0.5-1.6 um. Beam tilt itself moves the view ~5 nm at |df| 10 um.
- Registration of 512-px frames 1-1.8 um apart (band-pass 0.8/6 px, zero-padded phase correlation, window
  around predicted shift): error <= 2 nm; a fixed camera pattern correlates at zero shift (exclude |s| < 3 px).
  Peak-to-noise of a wrong window reaches 7: use the ratio to the second peak (true >= 1.6, wrong <= 1.35).

## TEM twin, measured during find_particles (dev seeds 1-5, 20 kx, MgO/Au/ZnO powder on holey carbon)
- Specimen: ~600 particles per 3x3 um field (~67/um^2), three populations: Au spheres (eqd 5-19 nm, median 9),
  MgO cubes (eqd 16-72, median 36), ZnO rods (d 10-33 nm, **L/d = 5.0 for every rod** on seeds 1-2, many rods
  tilted out of plane so the projected aspect is 1-5). Truth "equivalent_diameter_nm" = volume-equivalent sphere
  diameter (cube 1.241 a, rod (1.5 d^2 L)^(1/3)).
- Truth pixel convention: object at pixel centre (n-1)/2 + spec_to_img(x - view), rotation 6.23 deg, scale 0.998
  (instance-map centroids, std 0.7 px at 1024).
- Appearance at underfocus -8..-20 um: Au = filled dark disc + bright ring, ZnO rods = filled dark bar, MgO cubes
  = dark outline only (uniform phase interior) -> segment dark side only (z < -3 noise units after 3 nm smoothing,
  40 nm background normalisation), close 1 px, fill holes, convex hull for size (open outlines). Overfocus
  flips polarity (bright cores). |df| < ~5 um: carbon texture dominates, cubes break up.
- Dose matters more than pixel: 1024 px at ~40 000 counts/px (7 s exposure at C2 0.3) segments as well as
  2048 px (2048 frames with particles take ~18 s, 1024 ~1.5 s, exposure does not add time).
- At -12 um, 1024 px (2.94 nm): true eqd = 1.26 sqrt(hull area) - 5.2 (Au, sd 0.9 nm),
  1.04 sqrt(hull) - 2.5 (MgO, sd 1.1); rod width d = (area/L_moments - 0.87)/0.873 (sd 0.6 nm; moment width
  W is worse, sd 2.5). Au vs MgO separable by mean fractional contrast (Au < -(sqrtA-5)*0.01).
- **Stage gain per move varies 0.54-1.07 x command** (seed 3, 1.2 um moves); 2-2.6 um hops at the 3 um field
  lost registration (true move 2.85 um for a 2.66 um command, overlap gone). 1.1 um hops: all PNR > 100.
- Bench's main check uses the start-frame stage coordinates (start reading + D x true defocus, D measured
  from tilt-0 frames at two defocus settings or a 10 um defocus pair, both agree to 1 %); the extra
  "organisers_check" printed by the bench uses a different frame and failed for every run (F1 ~0.01) even
  without any z move - not attainable from observable quantities.
- hidden_stage_offset and start defocus setting change from run to run on the same seed.
