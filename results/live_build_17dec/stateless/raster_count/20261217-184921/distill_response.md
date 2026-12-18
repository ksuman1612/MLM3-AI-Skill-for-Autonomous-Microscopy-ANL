```general
- (General lessons, curated from development runs on the Titan twin and updated by task runs. Measurements in a run override them.)
- Frame cost: one 512 px BM_CETA frame took ~0.5-1 s in recent runs (including analysis) and 1.5-4 s in earlier ones (server load). Compare versions by frame count, not seconds.
  - 128-512 px requests cost the same (128/256 px still return 512x512). 1024 px is slower.
  - Nominal exposure up to ~2 s adds no visible run time on the twin, so use it to gain signal on weak contrast. Check for saturation (>0.5 % of lit pixels at the frame maximum) and cut the exposure if needed.
  - Lens, aperture, stage and read calls cost ~0.02-0.07 s each; trimming them gains nothing measurable.
- CPU can dominate: blur or median-filter on binned images, cache FFTs and kernels, avoid repeated full-frame filter banks. Print elapsed time.
- Frame economy (15->5, 11->5, 12->2, 5->1, 4->2 frames on different tasks):
  - Every frame must carry new information. Reuse the first frame as a tile or as one end of a measured pair. Tile overlaps can replace separate calibration frames.
  - Instrument properties (lens slopes, crossover, camera rotation/mirror, shift directions, estimator bias) are the same on every seed. Use them as defaults, check them in the run, and calibrate fully only when a check fails.
  - Ladder: full calibration with logging -> defaults + one correction + verification -> one-shot. If the task lessons hold a proven procedure, start there and keep the calibration as fallback.
  - Drop verification frames when ground truth shows the first estimate is well inside the tolerance.
- Fast path + proven fallback: a cheap path with a strict in-run check, falling back to the slower proven method, kept all seeds passing while speed was tuned.
  - A rejected fast path costs its own frames plus the fallback. Judge it by mean time over all seeds, and return the rejection reason.
  - Checks on small samples (~10 objects) reject good results by chance; scale the limits to the sample size.
- Stress tests can start far outside the stated range (stage Z more than 100 µm off was seen). Build a bounded search into the first version; unused, it adds no frames.
- Fallback search: try the most likely good state first (stage zero, original x/y, default beam, zero tilt). Reset changed settings at each site, cap the frames, return to the start value if nothing is confirmed.
- Validity checks: reject only what really biases the estimate (clipped, irregular, nothing lit). Use two levels, "usable" (go on, verify) and "regular" (one-shot allowed), with margin around logged values.
- Dark frames need an absolute count check; a lit fraction relative to the frame's own level reads 1.00 on pure noise. Unlit: mean ~3 counts; lit at ~100 kx, default beam: ~1e5 counts.
- Feedback strategy:
  - Training stops at the first failed seed. Return rejection reasons, alternative estimates (e.g. counts at several thresholds, with and without each filter) and a short summary in the dict; long logs get cut. These alternatives located a detector fault in one iteration.
  - Compare the returned last frame by eye with the detections; it showed both merged objects and false ones.
  - Once a version passes, change one thing per version. If a metric does not react to a component, stop tuning it and test another hypothesis.
  - Score = success/(1+t/300): ~11 s gives 0.965, ~7 s 0.978, ~2 s 0.993. Stop once everything passes and the remaining gain is under ~0.01.
- Error budget: true offset = final readback minus final metric. Compare with every logged estimate for bias and spread. Accept a one-shot step when the residual is <= half the tolerance.
- Signs: take them from a measured instrument direction and never assume det = +1: the BM_CETA-to-stage mapping is mirrored (det -1, rotation ~84° at 50-80 kx). A symmetric +S/-S pair cancels a constant bias.
- Illumination (default intensity ~0.457): lit disc ~1.1 µm across; fills the field at ~80-100 kx, ~37 % of the field width at ~20 kx, ~2 % at ~7 kx. Restrict statistics to the lit disc.
  - Lowering the intensity value widens the beam: lit radius grows by roughly 26 µm per unit of intensity near the default, somewhat less for larger steps. Spreading lowers the dose, so raise exposure with the area.
- Lit-disc centroid: smooth (sigma ~1.5 px), threshold at ~40 % of the disc's median level above background, open, largest component, fill holes, mask mean. Better than the convex hull; a smooth ellipse still has a valid centroid.
- Pixel size: metadata matches stage calibration within ~0.1 %. Trust the scale; measure only rotation/mirror.
- Phase correlation (dense texture, 512 px): smooth sigma 1, flat-field by sigma-24 blur, Hann window, whitened cross-power with Gaussian low-pass (0.15 cycles/px), parabolic peak. PSR: noise ~6-9, good 150-600. Keep shifts below ~0.4 field; a static beam edge or lost specimen gives confident false shifts, so also check the direction.
- Sparse particles: whitened phase correlation fails. Either correlate particle maps (z > ~3.5σ, clipped, blurred 1.5 px, overlap-normalised) in an annulus around the expected shift (accept z > 7, peak/second > 1.2), or match detected particle positions between tiles at fixed pixel size, searching only rotation and mirror, then refine by least squares.
- Small-object detection: a grey closing as background bridges neighbouring fringed particles and merges them; a masked local median does not. Film-hole edges are bright/dark lines that mimic strings of particles and need an explicit line test.
- Stage: one `absolute_move(StagePosition(...))` can set several axes. Read back after each move. Backlash exists unless the task says otherwise.
- Apertures are set exactly; defocus showed no history effect. Other settings show ~3e-3-5e-3 of the half-field: approach each from the same side.
- Iterative corrections: limit the step, compare the response with the prediction, return to the last good position if it is off. Restore every changed setting that is not the task's result in `finally`.
```

```task
- Status: solved. Best version: one 80 kx centre frame + 2x2 tiles at ~50 kx, with 80 kx tiling as fallback. Train 3/3 and holdout 3/3, mean error ~5 % (tolerance 15 %), mean ~7 s. It takes 5 frames when the fast path is accepted and 13 when rejected. Start from this version.
- Simpler proven version: nine 80 kx tiles with the same detector and overlap calibration. All seeds passed, ~4-5 % error, ~11 s.
- Specimen: gold is dark with ~1 % contrast and bright Fresnel fringes, ~50-60 particles/µm². Film holes have bright edges with dark lines on both sides.
- Detector (tuned at 1.513 nm/px; resample other magnifications to this pixel size):
  1. Smooth (sigma 1), background = masked local median of radius ~24 px computed on 2x2 bins, relative residual (bg-img)/bg, blur sigma 1, σ from the MAD.
  2. Fringe energy = |residual| above 3σ, blurred with sigma 3. Candidates are its local maxima with a dark peak ≥ 4.5σ nearby (13 px window).
  3. Line test: sample the energy 12-18 px from the peak in all directions. Reject the peak if the weaker of the best two arms ≥90° apart exceeds 0.45 of its own energy (hole edge).
  4. One detection per peak, strongest first, minimum separation 20 nm. Drop peaks weaker than 15 % of a strong neighbour within ~24 px (outer fringes).
  5. Bias: reads ~3-7 % low because close particles merge. Multiplying by ~1 + density·π·sep²/2 (~3-4 %) was added in a version that passed with the lowest mean error (~2.7 %).
- Mapping from tile overlaps, with no calibration frames:
  - Match particles seen in two tiles at the metadata pixel size, search rotation and mirror, refine by least squares. Accept with ≥10 hits, ≥4 more than the rival, and hits in both x and y neighbours.
  - Instrument values: rotation ~83.9°, det -1, scale/metadata ~1.000. Specimen = stage + A·(pixel - image centre), pixel order (col, row).
  - Fallback: stage steps of ~0.2 field along x and y from a reference frame, correlating particle maps.
- 80 kx path: non-LM, 0.5 s, field ~0.77 µm, 3x3 tiles for ~2x2 µm, with the centre tile doubling as first frame. Do not require each cell to fit fully in the lit area (that forced 3x4). Give each point to the tile that sees it furthest from an edge, add tiles only if coverage < 97 %, divide the count by the coverage.
- Fast path:
  1. 80 kx frame at the region centre.
  2. Switch to ~50 kx (~2.4 nm/px) and widen the beam ~1.4x directly from the known slope (intensity ~0.457 -> ~0.448). Check the cell is ≥96 % lit, otherwise measure the slope (2-3 more frames).
  3. Take 2x2 tiles at ~2 s nominal exposure (dose per area kept, then doubled), resample, detect, map from overlaps.
  4. Register the 80 kx frame to the tiles and compare the same area: recall ≥ 0.8 and similar counts, otherwise restore the beam and run the 80 kx path.
- Ownership: keep detections inside region_nm in the best-seeing tile, then merge cross-tile pairs closer than ~8 px. Very few duplicates remain.
- Failed variants and why:
  - Grey closing (3d+1 px) + hysteresis, one count per blob: passed in an earlier run but undercounted by 27 % here, because the closing bridges fringes and merges neighbours. Loosening the threshold did not help.
  - Fringe-energy peaks without the line test: +27 % from hole edges. Masking only long straight dark components missed them.
  - Splitting by intensity peaks or distance transform: +31 % to +110 %, because fringes are split. Single 5σ threshold with an area filter: only 42-66 % found.
  - ~50 kx with reduced exposure, default beam and the old detector: 36 % found. Low magnification needs the wider beam, more exposure and resampling.
  - ~50 kx at plain dose: often rejected, as weak particles (z < 8) were missed. Doubling the exposure fixed most seeds.
  - Single 1024 px frame at ~25 kx with a much wider beam and assumed rotation: all seeds passed, but mean time rose to ~11 s, no better than 80 kx tiling. Probably the fast path was rejected and the fallback ran (unconfirmed).
- Speed ideas (unconfirmed):
  - The 80 kx cross-check rejected a run on only ~10 particles (8 found, just under the limit by count rules). Use a sample-size-aware limit, or pick a denser check area.
  - Combine the 2x2 path with the close-pair correction. The remaining score gain is ~0.01 at most, so do not risk reliability for it.
```