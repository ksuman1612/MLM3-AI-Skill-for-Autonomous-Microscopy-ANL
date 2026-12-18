```general
- (Built-in general lessons, curated from development runs on the Titan twin and updated by later task runs.
  Task-independent; measurements in a run override them.)
- Frame cost: one BM_CETA frame takes about 1.5-4 s on the twin, depending on server load.
  - Size and exposure do not change the cost: 128/256 px requests still return 512x512 frames in the same time;
    exposure 0.02-0.2 s costs the same. Only 1024 px is slower.
  - Other calls (lens, aperture, stage, reads) cost ~0.02-0.07 s each. Run time is about frames x frame time + ~0.5-1 s.
  - Run time varies by ~1 s between versions with the same frame count (server load). Only cutting frames pays;
    trimming reads or CPU work gives < 0.005 score.
- Frame economy (confirmed on four tasks: 11->5, 12->2, 5->1, 4->2 frames, every seed passing):
  - Every frame must carry new information. Reuse the first frame as one end of a measured pair.
  - Instrument properties come out the same on every seed (lens crossover, Jacobian scale and rotation, shift
    directions, estimator bias). Build them in as defaults, check them in the run, and keep the full measurement
    as a fallback that is triggered only by a failed check.
  - Ladder that worked, in 3-5 versions: (1) a robust full calibration that logs every instrument quantity;
    (2) defaults plus one measured correction and a verification; (3) a one-shot correction once the logs prove it.
  - Verification frames can make the result worse. Near the target the signal is tiny and the estimator is in its
    weak regime. Drop the verification when ground truth shows the first estimate's error is well inside the tolerance.
- Error budget: reconstruct each seed's true offset as final readback minus the final metric. Compare it with every
  logged estimate to get bias and spread. Accept a one-shot step when the residual is ≤ half the tolerance.
- Sign ambiguity: an unsigned estimator becomes signed from a measured instrument direction (cos > 0.999 across
  seeds), or from a known jump larger than the whole start-state range.
- Constant bias: a symmetric +S/-S pair cancels it ((E+ - E-)/2). Do not fit a scale from the sum.
- Changing magnification changes illumination:
  - At the start magnification (~100 kx) the default beam lights the field.
  - At ~7 kx the same beam lit only ~2 % of the field. Spreading it to fill the field cut the dose ~50-80x, and the
    frames became pure shot noise.
  - Prefer measuring at the start magnification and shrinking the stimulus (tilt, step) to fit the field.
- Phase correlation that worked (512 px meso frames):
  - Smooth with sigma 1. Flat-field by dividing by a sigma-24 blur. Apply a Hann window.
  - Use a whitened cross-power spectrum with a Gaussian low-pass weight (sigma 0.15 cycles/px). Refine the peak
    with a parabolic subpixel fit.
  - Judge the peak by peak-to-sidelobe ratio (PSR, sidelobes outside a 13x13 box).
  - Pure noise gives PSR ~6-7. Good meso pairs give 150-300. Sub-pixel shifts on good frames give PSR 9-30.
- Failure modes that read as confident small shifts:
  - The specimen moves out of the field: the correlation locks on static structure (beam edge, fixed pattern)
    and returns ~0.
  - The shift exceeds half the field: it wraps round.
  - Size the stimulus so the worst-case shift stays below ~0.4 of the field.
- Estimators taken far from the start setting (e.g. a large trial step) can return rotated, wrong-size readings.
  Keep calibrating steps small, inside the regime the first measurement validated.
- A differential signal at one setting cannot separate seed misalignment from the wanted quantity. Use pairs taken
  at one setting of the other variables.
- Stage:
  - `absolute_move(StagePosition(z=..., a=0.0))` moves several axes in one call; it saves round trips.
  - The stage has backlash: read the position back after every move and compute with the readback.
  - Approach from one side for retries.
- Mechanism positions (apertures) are set exactly; no backlash was seen.
- Noise vs history: consecutive frames agree to ~1e-4-3e-4 of the half-field. Different setting history gives
  ~3e-3-5e-3. Approach every setting from the same side; use A-B-A only if the drift is comparable to the signal.
  Defocus showed no history effect.
- Lit-region analysis: smooth (sigma 1); background = 1st percentile; threshold 15-20 % of the plateau; keep the
  largest blob and fill its holes. Reject the frame if the blob is empty, touches the edge or covers > 97 % of the field.
- Power spectra: normalise by the mean, clip at ±5 MAD, apply a Hann window, radial average.
  `img.metadata.binary_result.pixel_size.x` gives a usable pixel size.
- Jacobians: never assume a sign or scale you have not measured. Limit each step, keep the best point, and revert
  on worsening.
- Restore changed beam settings and tilt in `finally`. Print per-frame measurements; the log is the main diagnosis tool.
```

```task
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
```