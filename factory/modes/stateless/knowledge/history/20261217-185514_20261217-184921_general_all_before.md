- (Built-in general lessons, curated from development runs on the Titan twin and updated by later task runs.
  Task-independent; measurements in a run override them.)
- Frame cost: one BM_CETA frame takes about 1.5-4 s on the twin, depending on server load.
  - Size and exposure do not change the cost for 128-512 px requests: 128/256 px still return 512x512 frames in the
    same time, and exposure 0.02-0.5 s costs the same. 1024 px frames are slower.
  - Lens, aperture, stage and read calls cost ~0.02-0.07 s each. Run time ≈ frames x frame time + CPU.
- CPU can dominate:
  - Masked Gaussian backgrounds with sigma up to 256 px on 1024² frames took ~60 s of a 92 s run.
  - Do large-sigma blurs on binned images, cache FFT kernels, and avoid repeated full-frame filter banks.
  - Print the elapsed time per frame so CPU and camera time can be told apart.
- Frame economy (confirmed on four tasks: 11->5, 12->2, 5->1, 4->2 frames, every seed passing):
  - Every frame must carry new information. Reuse the first frame as one end of a measured pair, and as a data tile.
  - Instrument properties are the same on every seed (lens crossover, Jacobian scale and rotation, shift directions,
    estimator bias). Build them in as defaults, check them in the run, and fall back to the full measurement only
    when a check fails.
  - Ladder that worked: (1) a robust full calibration that logs everything; (2) defaults plus one measured correction
    and a verification; (3) a one-shot correction once the logs prove it.
  - Drop verification frames when ground truth shows the first estimate is well inside the tolerance.
- Feedback strategy:
  - Training stops at the first failed seed, so a failing skill only ever gets feedback on seed 1.
  - Return several alternative estimates as diagnostics (e.g. counts with and without splitting, different
    thresholds). Compare them with the reported truth and you get the fix in one iteration instead of several.
  - Once a version passes, change one thing per version. A speed change (e.g. a different magnification) can silently
    break the analysis tuned at the old setting.
  - When a metric is stuck at the same value across versions whatever you change, stop tuning that component.
    A/B-test the remaining hypotheses one per version, using the returned counts as the probe.
- Error budget: reconstruct each seed's true offset as final readback minus the final metric. Compare it with every
  logged estimate to get bias and spread. Accept a one-shot step when the residual is ≤ half the tolerance.
- Sign ambiguity: make an unsigned estimator signed from a measured instrument direction (cos > 0.999 across seeds).
  Never fill in a failed axis by assuming det = +1; mirrored camera mappings are possible.
- Constant bias: a symmetric +S/-S pair cancels it ((E+ - E-)/2). Do not fit a scale from the sum.
- Illumination depends on magnification (default C2 / intensity ~0.457):
  - It fills the field at ~80-100 kx (at 80 kx a dark corner still shows), lights only ~37 % of the field width at
    ~20 kx, and ~2 % at ~7 kx. The lit disc is ~1.1 µm across in specimen space.
  - Always check the lit fraction of the first frame before any analysis; restrict statistics to the lit disc.
  - Spreading the beam lowers the dose. Raise the exposure instead of trusting full-field statistics.
- Pixel size: the metadata pixel size matches stage-step calibration within ~0.1 % (2.306 vs 2.307 and 1.515 vs
  1.513 nm/px measured). Trust it for scale; measure only the rotation/sign.
- Phase correlation that worked (512 px meso frames with dense texture): smooth sigma 1, flat-field by a sigma-24
  blur, Hann window, whitened cross-power with Gaussian low-pass (0.15 cycles/px), parabolic subpixel peak.
  Judge by PSR (sidelobes outside 13x13): noise ~6-7, good pairs 150-300.
- Sparse particles on shot noise: whitened phase correlation fails (PSR ~8). What worked instead:
  - Correlate particle maps (z above ~3.5σ, clipped, blurred 1.5 px), normalised by the overlap of the valid masks.
    Search only an annulus around the expected shift length.
  - Accept with z > 7-8 and peak/second > 1.2-1.3. Solve the 2x2 matrix by least squares over the stage-step pairs.
    Residual ~0.0-0.05 px.
- Blind rotation+scale searches between sparse particle maps are ambiguous (peak/2nd ~1.09). Measure the geometry.
- Failure modes that read as confident small shifts:
  - The specimen leaves the field, or a static beam-disc edge dominates: the correlation returns ~0 with high PSR.
  - The shift exceeds half the field and wraps round. Keep the worst-case shift below ~0.4 field.
- Stage: `absolute_move(StagePosition(x=, y=))` moves both axes in one call. Read the position back after each move.
  Backlash exists unless the task says otherwise.
- Apertures are set exactly. Defocus showed no history effect. Other settings show history effects of
  ~3e-3-5e-3 of the half-field; approach each setting from the same side.
- Particle images on the twin carry Fresnel fringes/halos, so blobs are thin and irregular (median area ~90 px but
  inscribed radius ~2 px at 1.5 nm/px).
  - Splitting blobs by intensity maxima, by area ratio or by distance-transform h-maxima overcounts by 30-110 %.
  - One detection per hysteresis blob was accurate to ~1-3 %.
- Restore magnification, intensity, defocus, tilt and stage in `finally`. Print every per-frame measurement.
