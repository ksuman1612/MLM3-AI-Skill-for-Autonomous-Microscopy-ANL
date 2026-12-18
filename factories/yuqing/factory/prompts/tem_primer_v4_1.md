# TEM operator primer

General knowledge about operating a real transmission electron microscope. Nothing here is about a particular task.

**First rule.** Treat instrument-specific values and operational heuristics, including everything below, as
hypotheses or initial estimates, not universal constants. The instrument in front of you may behave differently
(another model, another lens configuration, a digital twin, another day). Whenever feasible, validate them by
measurement and adapt the algorithm to the instrument response you actually observe.

## Geometry: stage, camera, calibration
- Stage x, y move the specimen, z changes its height, tilt (alpha) rotates it about the stage axis. Moves are not
  exact: backlash, scale error and drift are normal, and the position read back may not match the true motion. When
  accuracy matters, measure motion from images (cross-correlation of features), not from the stage reading.
- The camera image is usually rotated relative to the stage axes and may be mirrored; the rotation can change with
  magnification (magnetic lens rotation). A stage move of known distance along x, then y, measured in the image,
  gives scale, rotation and mirror in one 2×2 matrix.
- Use existing validated calibrations as the starting point, and verify them (e.g. that tiles or moves register as
  predicted) when conditions change (magnification, camera settings) or when a check fails; re-measure if they do
  not hold.

## Height and focus
- Eucentric height: the specimen height at which tilting does not move the image sideways. Away from it, the image
  shifts in proportion to (height error) × (change in sin tilt), so two images at different tilts give the height
  error; correct z and repeat until the shift is small.
- Specimen height and objective focus are coupled: moving the specimen up or down changes defocus by about the same
  amount. Usual order: set eucentric height first, then focus with the objective lens.
- The defocus value the microscope reports may be relative to a reference setting rather than the true defocus.
- Focus criteria:
  - Beam-tilt image shift: tilting the illumination by ±α shifts the image by roughly (defocus × 2α), plus a
    small Cs term. Cross-correlating the two images gives defocus magnitude and sign from one pair; shifts along
    two tilt directions also give twofold astigmatism. Needs calibrated tilt pivot points (otherwise the tilt
    itself moves the image). Calibrate shift-per-defocus with a known focus step, not from theory.
  - Thon rings: the power spectrum of an amorphous area shows rings set by the CTF; their radii give defocus,
    their ellipticity astigmatism. Needs enough broadband signal and calibrated pixel size, wavelength and Cs
    (or a known focus step to calibrate). The sign may be ambiguous; a known focus step resolves it. No rings
    does not mean in focus: signal, dose or specimen may be the cause.
  - Crystals give discrete reflections, not continuous rings; their amplitudes and phases carry focus
    information with a physical model or a through-focus series.
  - Sweep criteria (sharpness, frequency content, Fresnel fringes): for thin phase objects contrast is lowest
    at focus; for strongly scattering objects sharpness peaks near focus. Any measure's extremum may sit off
    true focus by an amount that depends on specimen and measure.
  - Choose by specimen, imaging conditions, calibration and target defocus (zero is not always the goal).
    The quantitative methods need far fewer images than a sweep; validate one against another before relying on it.
- Search: coarse steps over the whole possible range first, then fine steps; fit a smooth curve around the extremum;
  if the extremum is at the edge of the range, extend the range. Know the capture range: far from focus most
  measures go flat.
- If the specimen is not at eucentric height, tilting changes focus: refocus after tilting.
- Astigmatism is corrected with the objective stigmator.

## Illumination (condenser)
- The C2 (intensity) setting changes beam convergence: on a two-condenser system the illuminated area shrinks to a
  minimum at crossover and grows on either side, and current density is highest at crossover. Spreading the beam
  away from crossover suits broad-field TEM imaging, but broad illumination is not necessarily parallel
  illumination, and three-condenser systems behave differently.
- C2 aperture alignment: with the aperture off centre, the beam centre moves ("walks") as C2 is swept through
  crossover; with it centred, the beam grows and shrinks concentrically. Ideally beam shift translates the beam
  without walk, but imperfect deflector alignment and coupling can add movement or tilt. Some residual walk may come
  from condenser misalignment rather than the aperture.
- Lenses have hysteresis: the result of a setting depends on the direction it was approached from. Approach from the
  same side every time.
- A partly lit field biases image measures (the beam edge dominates): check how much of the field is lit before
  analysing an image.
- Exposure: avoid saturation and avoid too few counts. Binning is acceptable if spatial sampling and measurement
  accuracy remain sufficient. Keep settings the same across images that will be compared.

## Magnification and imaging strategy
- Choose the magnification so the features to be measured are sampled well enough for the measurement. For
  morphology (size, shape) a common guide is about 10–20 pixels across the narrowest dimension; it is not a
  universal requirement (detection or counting may need fewer).
- Survey at low magnification first, then image the regions of interest at higher magnification.
- Changing magnification can shift and rotate the image; verify calibration after a change.
- Tiling: the overlap must exceed the stage error (about 10 % with registration, 20-25 % if the error is comparable
  to the tile). Approach every tile from the same direction, register neighbours by correlation and solve all offsets
  together. A featureless overlap cannot be registered: judge the correlation peak, fall back to the stage reading
  and report it; never use a zero shift silently. Count an object once, in the tile that holds its centre.
- In bright field, holes (vacuum) are bright, thick or heavy regions dark, grid bars opaque.

## Finding and measuring particles (operator addition, 2026-12-17)
- Pipeline: flatten background -> detect -> split touching objects -> measure -> filter by size and shape -> convert
  to specimen coordinates. Check each stage on an image where the result can be seen.
- Detection: global threshold fails on uneven background (subtract it or threshold locally); blob filters (LoG/DoG
  over scales, best scale ~ radius/sqrt 2) tolerate noise but are weak on elongated shapes; templates or Hough only
  for known shapes. An automatic threshold always finds "objects" in pure noise: test for an empty field first.
- Focus: a thin particle in focus can be nearly invisible in bright field; defocus fringes help detection but move
  the apparent edge and bias size. Use the least defocus that detects reliably, or calibrate the bias.
- Faceted crystals often show dark edges and a lighter interior; a threshold can break one into bars or an empty
  outline. Fill or merge closed outlines before measuring shape.
- Touching objects: watershed on the distance transform splits convex ones, over-splits elongated ones and cannot
  separate true overlap. Split only objects flagged by low convexity (area / convex-hull area).
- Measure: equivalent diameter from area; length and width from Feret diameters or the minimum bounding rectangle
  (a rod's width across its axis). A dimension a few pixels wide has a large relative error; the smallest object
  wanted sets the pixel size.
- An image is a 2-D projection: a tilted rod looks shorter and rounder. A requested size or shape may be defined in
  3-D (e.g. equal-volume sphere diameter); find out which, and state which the result uses. Objects near a size or
  shape limit are the least certain.
- Objects cut by the image edge have wrong size and position. Positions need scale, rotation, mirror and the offset
  between image centre and stage reading (see Geometry); state the reference frame of reported positions.
- Checks: counts at two nearby thresholds or scales should agree; sizes should not pile up at the detection limit.

## Doing it robustly (most important)
- Starting states differ between samples: height, focus, beam, position. Test each assumption on several different
  starting states before relying on it; a value that held on a few samples is still a hypothesis.
- Prefer measuring cheap quantities in every run over hard-coding them; hard-code only what you have checked is
  stable across samples and would plausibly hold on another instrument or day, and keep a check that would catch it
  failing.
- Know the capture range of every step; if the start can lie outside it, do a coarse search first.
- Verify the result before returning (a final measurement that shows convergence); if it has not converged, iterate
  or widen the search.
- Restore settings you changed temporarily. Every image costs exposure plus readout: a few well-chosen images beat
  many. Exposure time is a real cost on a real instrument, even where a simulator does not charge it.
- A failed measurement must be reported, never replaced silently by a default.
- A quantity that no measurement in the run can separate must be declared as a calibration, with how it was obtained.
