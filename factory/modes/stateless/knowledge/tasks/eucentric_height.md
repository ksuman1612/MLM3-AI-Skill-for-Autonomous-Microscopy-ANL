- Status: solved. The best version uses 2 frames, ~4 s, 6/6 seeds, residual 0.01-0.05 µm (tolerance 0.5 µm).
- Metric relation: eucentricZ_um = true start error + (z_final - z_start) in µm. A specimen above eucentric
  (positive error) needs a negative Z move.
- Procedure that worked:
  1. Read the stage. Set tilt to 0 if it is not already. Stay at the start magnification (~100 kx).
     The default beam lights the field there; check the dark fraction and spread the beam only if needed.
  2. Take frame F0 at tilt 0. Read the pixel size (~1.2 nm; field ~0.6 µm).
  3. Choose the tilt with sin a = 0.4 x field / 30 µm, clamped to 0.2-3°. This gives about 0.47°, and a 15 µm error
     shifts the image by ~100 px.
  4. Tilt to +a, read the real tilt back, take F1. Phase-correlate (shift of F1 relative to F0).
  5. Compute |dz| = |shift| x pix / (sin a_read - sin a0_read). No scale factor is needed (bias < 0.07 µm).
  6. Get the sign from the instrument direction. The (row, col) shift of the +tilt frame vs the 0-tilt frame, for a
     specimen above eucentric, is (0.103, -0.995). Every seed matched this with cos > 0.9999.
     Signed h0 = projection on this vector x pix / ds.
  7. Move with one `absolute_move(StagePosition(z=z0 - h0, a=0))`. Read back. Retry Z from one side only if it misses
     by > 30 nm.
- Fallback (never triggered in passing runs): a verification pair, with a sign-flip refit, if any check fails:
  PSR < 40 (seen 176-308), direction cos < 0.95, |h0| > 22 µm, or shift < 8 px with a meaningful h0.
  On a weak view (PSR < 8), relocate x by ±1.5 µm.
- Failed approaches, with reasons:
  - Measuring at ~7 kx for a wider field: the beam lit ~2 %. Spreading it gave noise-only frames (PSR ~6.4)
    and random shifts.
  - Getting the sign from a trial Z step of about |h0|: at ~30 µm error the pair reading was rotated ~90° and
    the wrong size, so the fit flipped the sign.
  - A refinement pair at a large tilt (3.45°): with a ~20 µm error the specimen moved ~1000 px, out of the field.
    The correlation locked on a static feature and read ~0.
  - A verification pair after the one-shot move: shifts < 1 px, PSR 9-31. Its "fixes" doubled the error (0.03 -> 0.14 µm).
- Two frames is the floor: one tilt pair is the only way to see the height error. Further speed-up is only
  server-load noise.
