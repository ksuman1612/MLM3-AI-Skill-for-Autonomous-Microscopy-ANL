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
