- Status: v004 passed train 3/3 and holdout 3/3, with errors 1-3 % against a 15 % tolerance. It took ~31 s for
  15-16 frames (12 tiles + 1 reference + 2-3 calibration steps). Gold particles are dark, about 1 % contrast against
  the background, at a density of order 50 particles/µm².
- Working procedure (v004):
  1. Go to 80 kx (non-LM; 1.513 nm/px, field ~0.77 µm, beam just fills it) and use exposure 0.5 s.
  2. Take a reference frame at the region centre. Auto-exposure check: if >0.5 % of lit pixels sit at the frame
     maximum, cut the exposure 4x. It is unconfirmed whether this ever triggered.
  3. Estimate the particle size from z>6 blobs. Set the closing size to 3*d+1 px and the typical peak contrast P to
     the median blob peak.
  4. Detector: smooth the image (sigma 1) and take the background as a grey closing. Compute the relative residual
     (bg-img)/bg, then blur it with sigma max(0.8, d/8). Holes stay as steps in the closing, so they give no false
     particles.
  5. Hysteresis: grow from lo = med + max(3.5σ, 0.15P) and accept blobs with a peak ≥ hi = med + max(6σ, 0.30P) and
     area ≥ 3 px (σ = MAD of the lit valid area). Reject long thin lines.
  6. Count one particle per blob, with no splitting.
  7. Calibrate the mapping: take stage steps of min(0.2 field, 0.4 disc radius) along +x, +y, … from the reference.
     Correlate particle maps, solve A by least squares, and accept when scale/metadata is within 0.85-1.15 and
     anisotropy is below 1.12. Two steps were usually enough.
  8. Plan the grid: find the smallest nx x ny whose cell boundary, mapped into the frame, lies inside the lit disc
     minus a margin (closing/2 + 0.6 d + ~5 px). This gave 3x4 for ~2x2 µm.
  9. Centre each cell on the lit-disc centre, offset by A·(disc centre - image centre).
  10. Ownership: map detections to specimen coordinates as stage + A·(pixel - image centre) with (col, row) order.
      Keep a detection only if it lies in the region and in that tile's own cell.
  11. Merge cross-tile pairs closer than 0.5 d. This removed 0 duplicates, because ownership already handles overlap.
- Failed variants and why:
  - At ~2.3 nm/px, splitting by intensity peaks plus the area ratio gave 2.1x the true count.
  - Single-threshold 5σ blobs with an area filter at 0.2·A_d undercounted to 42-66 %. Contrast is weak, and small
    particles were dropped.
  - Distance-transform splitting at 80 kx gave +31 %, because fringe-ringed single particles were split.
  - v005 dropped to ~50 kx with a 3x3 grid and exposure scaled by (M/80)². It counted only 36 % of the truth.
    Detection at lower mag (particles ~4-7 px) and/or the lower exposure broke. Keep 80 kx unless a lower mag is
    validated by comparing blob counts on the same area at both mags.
- Speed ideas (unconfirmed):
  - Use the reference frame as a tile.
  - Use the metadata pixel size plus a measured rotation/sign from a single stage step, checked by a second step only
    if z or ratio is weak. First log the rotation and det sign of A; they should be the same on every seed.
  - Each saved frame is worth ~2 s.
