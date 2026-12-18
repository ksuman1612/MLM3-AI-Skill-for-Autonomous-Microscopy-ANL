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
