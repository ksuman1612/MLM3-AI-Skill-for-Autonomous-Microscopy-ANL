# SPEC: `find_particles` skill (Challenge 3.13)

## 1. Role
A TEM skill with no LLM inside. It surveys the 6 × 6 µm square around the stage position at the start, on the
MgO/Au/ZnO powder, and returns the stage position of every particle whose size and shape match the request.
It works the way an operator does: spread the beam, set the height, calibrate the image against the stage, tile,
measure, report.
This file is also the task description that the factory's LLM receives. The procedure in §3 is a hand-written
reference. It passed all 5 development seeds on the twin (table in §6). It uses no answer key, only images and
stage readings. Follow it; numbers marked *tunable* go into `SKILL["parameters"]`.

## 2. Expectation
**Pass:** F1 ≥ 0.6 on every seed, including seeds the factory never saw (held-out 50–54, final 100–104,
and specimens other than this powder). Score = success rate ÷ (1 + mean time / 300 s).
The reference took 80–110 s per seed.

**How you check it yourself (no code reading needed):**
1. *Table.* The factory prints one line per seed:
   - `true` (particles in the answer key), `found`, `matched`, `f1`, seconds;
   - the skill's own `info`: tiles placed, tiles lost, worst stitching residual (px), measured rotation and
     mirror, measured stage-move scale.

   Compare `true` with §6. Healthy run: 0 tiles lost, residual ≤ 6 px, rotation ≈ 84° with mirror,
   move scale 0.6–1.2.
2. *Plot.* `dev/plot_mosaic.py` is a checking script, not part of the skill; it may use the twin's truth.
   Run the factory runner with `FACTORY_SAVE_FRAMES=/tmp/framesN.npz`, then run
   `python dev/plot_mosaic.py /tmp/framesN.npz`. It works for any skill: every survey frame the skill took is placed
   where the twin really imaged it. The plot shows:
   - the skill's finds as circles;
   - the answer key as crosses: green = matched, red = missed, orange = false find.

   How to read it:
   - Misses clustered in one tile → that tile was misplaced.
   - All finds shifted, rotated or mirrored → the image-to-stage calibration is wrong.
   - Red crosses along carbon strands → the support filter is too strict.
   - Orange circles on strands → the support filter is too loose.

## 3. Procedure (measured on the twin, 2026-12-16)

**Start state:** the bench does not prepare the column for this task. It inherits what `center_c2_aperture` left:
- C2 intensity 0.457, i.e. crossover, so only a small spot of the field is lit;
- specimen height 15–45 µm off eucentric, either sign;
- magnification about 20 kx.

**The twin's stage:** each x/y move shifts the specimen by a hidden 0.84 ± 0.12 of the asked distance, plus 7–17 nm
backlash on reversal, while `stage.position` reads exactly what was asked. **Never place anything by the stage
reading after a move. Measure every move from the images.**

1. **Spread the beam and set the height.**
   - Save the start magnification and intensity.
   - Set `m.optics.intensity = 0.30` (*tunable*). At 0.30 the field is lit evenly; at 0.40 the corners are dark.
   - Then call the sibling `eucentric_height.run(m)`, loading `eucentric_height.py` from the same folder by file
     path. It leaves the objective at eucentric focus, and its 17–26 s count in this skill's time.

   *Why:* at crossover nothing can be seen. Called at crossover, the sibling failed 3/3; after spreading it ended
   0.00–0.28 µm off on 13/13 tries. Height error also moves the view sideways by about (50, 35) nm per µm, and
   blurs the image.

   Do not call `tem_autofocus` (150–170 s, not needed) or `center_c2_aperture` (it moves an aperture).
   If the sibling raises, keep going and add a warning.
2. **Reference frame.**
   - Store `df_e = focus.defocus` (eucentric focus).
   - Set the magnification to the available value nearest 36 kx (*tunable*). At 36 kx with 1024 px: 1.605 nm/px,
     1643 nm field.
   - Read the stage position: this is the **reference**. All answers are reference + offset in stage axes.
   - Take a frame at `df_e − 3 µm`, then the reference frame at `df_e − 5 µm` (1024 px, 1 s, *tunable*).
   - Phase-correlate the two frames to get the image walk `s` between them, and extrapolate to zero defocus:
     true-focus centre `c0 = centre − 2.5·s`.

   *Why:* at focus the particles are weak-phase objects and nearly invisible; −5 µm gives clear contrast.
   Defocus walks the image about 2 nm per µm (beam tilt). The factory scores in the frame of the stage reading at
   that moment; it corrects the twin's hidden offset from before the run, which no skill can see.
3. **Image → stage calibration, every run.**
   - Move the stage +600 nm in x and take a frame; then +600 nm in y and take a frame.
   - Register each frame against the previous one. Use the overlap-crop phase correlation of step 5, with a search
     radius of 1.3 × the asked move in px.
   - Normalise both measured shift vectors. The nearest orthogonal matrix (SVD, Procrustes) gives the rotation and
     mirror. Length comes from the metadata pixel size.

   *Why:* the image is rotated about 84° and mirrored relative to the stage, and each move has its own random
   scale, so only directions are reliable. Keep the two frames as tiles.
4. **Tiles.**
   - Use a 5 × 5 grid of view centres at offsets (i − 2) × 1100 nm (*tunable*) from the reference. This covers
     ±3 µm with about 33 % overlap between neighbours.
   - Visit the tiles ring by ring outward from the centre, by angle within a ring, so every new tile overlaps
     tiles that are already placed.
   - Move with `relative_move` from the *measured* current view to the target. Divide each axis by the running
     median of measured ÷ asked move (clipped 0.6–1.2).
   - All tiles at −5 µm, 1024 px, 1 s.
5. **Place each tile from the images.**
   - Predict its shift from the measured current view.
   - Register it against every placed tile whose predicted overlap is ≥ 120 px in both axes:
     - crop the predicted overlap;
     - phase correlation with a Tukey window, 2× binned, band-pass (σ 0.7 to 10 px), searched within
       0.4·|move| + 60 px;
     - then a fine pass on the corrected overlap (band-pass σ 1 to 20 px, radius 6 px, sub-pixel peak).
   - Keep matches with peak ≥ 50 std (*tunable*) that agree within 8 px with the strongest one.
   - If nothing matches, retry with double the radius. If that fails, dead-reckon the position and retry the
     tile at the end.
   - Finally solve all pairwise shifts together by weighted least squares (weight √min(peak, 200)). Repeatedly
     drop edges whose residual is > max(6 px, half the worst).

   *Why:* phase correlation of whole tiles failed for partial overlaps. On 93 tile pairs the crop method had
   0 failures, with a median error of 0.9 px.
6. **Detect and measure particles in each tile.** Image r = smooth(σ 1)/background(σ 20) − 1, normalised by its MAD.
   - **Edge energy** e = smooth(|r|, σ 1.5). Mask = e > median + 5 MAD (*tunable* k), opened, holes filled.
     Blobs < 10 px are dropped, and so are blobs touching the frame border.
   - **Support (holey/lacey carbon):** a blob longer than 300 nm with solidity < 0.5, or hollow, is support, not a
     particle. Particles sitting on it appear as closed rings inside it: take each enclosed hole
     (≥ 3 px, ≤ 300 nm, solidity ≥ 0.6, axis ratio ≤ 2.5) dilated by 6 px. Also build a low-threshold
     (3 MAD) mask of thin lines longer than 150 nm. Drop ordinary blobs within 4 px of support or of thin lines.
   - **Outline closing:** thin flat particles show only their outline. Close the low-threshold mask (2 px) and
     fill it. If a fragment lies in one filled region more than 2× its own area (≤ 300 nm, solidity ≥ 0.8),
     use the whole region.
   - **Real particle test:** the 10th percentile of r/MAD inside the blob must be < −3 (dark core). A ring on the
     support also needs a 90th percentile > 1 (bright fringe).
   - **Size:** threshold e at 0.3 of the blob's peak to get its area A; from the second moments get length L and
     width W (4σ each). Remove the defocus fringe δ = 1.64 nm from each side: Wc = W − 2δ, Lc = L − 2δ,
     Ac = A·(Wc/W)·(Lc/L). Then size = 0.929·(Ac·Wc)^⅓ and aspect = Lc/Wc.
     This matches the bench's `equivalent_diameter_nm` within −4 % to +3 % (scatter 6–8 %).
7. **Merge and select.**
   - Stage offset of a blob at pixel u in tile i: X = A⁻¹(u − S_i − c0). A⁻¹ is the inverse of
     (rotation ÷ pixel size); S_i is the tile's solved shift.
   - Process blobs farthest from a tile edge first. Drop a blob within max(6 nm, 0.4 × size) of one already kept.
   - Keep blobs with |X| ≤ 3000 nm on both axes and size within `size_nm`.
   - Needle request (`aspect[0]` ≥ 2) → keep aspect ≥ 1.6 (*tunable*); round request → keep aspect < 1.6.

   *Why 1.6 and not 3:* the rods are 2–9 px wide, so their measured aspect is compressed. 1.6 gave the best F1
   on all seeds.
8. **Return** `positions_nm = reference + X`, in nm. Always, also on error (use `try/finally`):
   - stage back to the reference x/y;
   - defocus back to `df_e`;
   - start magnification and intensity restored.

## 4. Input and output
`run(microscope, size_nm=[10.0, 30.0], aspect=[3.0, 50.0], **tunables)`.
- The bench gives `size_nm` ∈ {[10,30], [20,60], [40,120]} and `aspect` ∈ {[1,1.6] round, [3,50] needles}.
- Output: `{"positions_nm": [[x, y], ...], "info": {...}}`, in absolute stage nm.
- `info` holds the operator's table values from §2: `tiles`, `lost`, `ls_resid_px_max`, `rot_deg`, `det`,
  `move_scale`, `walk_px`, `candidates`, `eucentric`, `warnings`, `seconds`.
- No prints of debugging lines.

## 5. Limits
- **Never touch:** high tension, gun, apertures, stigmators and alignments, stage tilt (α = β = 0), stage Z except
  through `eucentric_height`. Never go beyond the square plus one tile.
- No LLM, no network, no `twin.*` and no built-in auto functions inside `run`.
- **No seed-fitted values:** the bench passes only `size_nm` and `aspect`. Everything else is measured in each run,
  or is a tunable default chosen over many seeds. The answer key in §6 is for checking only and never enters
  the skill.
- **Time:** target ≤ 150 s. If a run passes 600 s, stop tiling and return what has been found (a partial list
  earns F1; a crash earns 0).

## 6. Reference results (bench `check`, factory runner, dev seeds; truth only used for scoring)

| seed | size_nm | aspect | true | found | matched | F1 | time | note |
|---|---|---|---|---|---|---|---|---|
| 1 | [10,30] | needles | 222 | 181 | 149 | 0.74 | 80 s | |
| 2 | [20,60] | round | 451 | 442 | 393 | 0.88 | 85 s | |
| 3 | [10,30] | needles | 257 | 198 | 167 | 0.73 | 86 s | |
| 4 | [40,120] | round | 148 | 100 | 99 | 0.80 | 83 s | 1 tile lost, still placed later |
| 5 | [20,60] | round | 393 | 346 | 319 | 0.86 | 77 s | sibling left the height 2.1 µm off |

All runs used the 5 × 5 grid. The worst stitching residual was 0.6–1.0 px in every run where it was logged. Positions agree with the answer key within 2–9 nm
(median offset to the nearest particle).
On seed 5 the `eucentric_height` sibling ended 2.1 µm off, so the true defocus was −2.9 µm, not −5 µm. Sizes came
out 5–12 % low, but the run still passed.

**Matching rule:** a find matches a true particle within 0.5 × its equivalent diameter + 5 nm.
**Weak point:** needles (F1 0.73–0.74). The errors are:
- short rods measured as round;
- faint rods not detected;
- large thin MgO cube outlines broken into rod-like fragments.

**Other specimens** (single frames, same detector): Au on holey carbon 0.81; FeOx core-shell 0.94/0.57;
MgO small cubes 0.80; needles on lacey carbon 0.57/0.60. Lacey carbon is the hardest support.
