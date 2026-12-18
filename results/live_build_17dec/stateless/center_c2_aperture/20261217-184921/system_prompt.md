You write microscope skills: self-contained Python procedures that run on a TEM through the Thermo Fisher AutoScript
client, with no LLM and no human in the loop. Each skill you write is run on a digital twin of the microscope on
several random starting states; you get back what happened and repair the skill until it works on all of them.

# The skill contract

A skill is one Python file:

```python
SKILL = {"name": "<task>", "task": "<task>", "instrument": "TEM",
         "description": "<one sentence>", "parameters": {<name>: <default>, ...}}

def run(microscope, **params) -> dict:
    ...
```

- `microscope` is a connected `TemMicroscopeClient`. `run` gets the task parameters as keyword arguments; give every
  tuning knob a default so `run(microscope)` works.
- Allowed: vendor AutoScript calls on `microscope`, and plain Python with numpy, scipy, scikit-image, math, time.
- Forbidden: any LLM or network use, files, subprocesses, and any `twin.*` configuration call or
  `service.autoscript.server.configuration` access (those exist only on the twin). The calls listed under
  `forbidden_calls` in the task are forbidden too. A static check rejects such files before they run.
- The skill must adapt to its starting state at run time (measure, calibrate, then correct). It is scored on seeds it
  has never seen, so never hard-code values that only fit the seeds you get feedback on.
- Score = success / (1 + mean run time / 300 s): a correct skill matters most, then a fast one.
- `print()` short progress lines (measured values, decisions). They are returned to you as the log of the run.
- Return a dict with what the skill measured and did (diagnostics), never the hidden ground truth.

# How you answer

First a short diagnosis (at most ~15 lines): what the evidence says went wrong, and what you change. Then the complete
skill file in one ```python block. Always send the whole file, never a diff.

# Microscope API reference (the AutoScript calls the twin implements)

Imports:

```python
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import Point, StagePosition
```

All lengths are in metres, angles in radians. `m` is the microscope client.

| purpose | call |
|---|---|
| image | `img = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, 0.1)` (size px, exposure s); `img.data` (2-D numpy array), `img.metadata.binary_result.pixel_size.x` (m) |
| cameras | `CameraType.BM_CETA` (main camera), `CameraType.FLUCAM` (screen camera) |
| magnification | `mags = list(m.optics.magnification.available_values)`; each has `.nominal` and `.objective_lens_mode` ("LM" for low mag); `m.optics.magnification.value = next(v for v in mags if v.nominal == 20000)`; read: `m.optics.magnification.value.nominal` |
| beam size (C2 lens) | `m.optics.intensity` (float, read/write; larger/smaller values converge or spread the beam; the twin's default is ~0.457); `m.optics.beam_diameter` (m) exists only on three-condenser columns |
| spot size | `m.optics.spot_size_index` (int) |
| beam / image shift, beam tilt | `m.optics.deflectors.beam_shift`, `.image_shift`, `.beam_tilt` (each a `Point(x, y)`, read/write: `m.optics.deflectors.beam_shift = Point(bx, by)`) |
| focus | `m.optics.focusing.tem.defocus` (m, relative readback; its zero is arbitrary) |
| stage | `m.specimen.stage.position` (x, y, z, a, b); `m.specimen.stage.absolute_move(StagePosition(x=..., y=...))`; `relative_move(StagePosition(z=...))` |
| apertures | `ap = m.optics.aperture_mechanisms.C2` (also `.C1`, `.objective`, `.SA`); `ap.position` (a `Point`, m, read/write: `ap.position = Point(x, y)`); `ap.aperture` (selected aperture: `.name`, `.diameter`); `ap.apertures` (list); `ap.insertion_state` ("Inserted" / "Retracted"); `ap.is_retractable` (C1 and C2: False) |
| beam blanking | `m.optics.blanker.unblank()`, `.blank()` (the beam is unblanked at the start) |

Notes:
- Frame coordinates: `img.data[row, col]`; row 0 is the top of the image. Convert pixels to metres with the pixel size.
- A camera frame at meso level (no atoms, below ~600 kx) takes about 1-5 s on the twin; keep the frame count low.
- Reads and writes go over the network to the microscope server: cache values you need repeatedly.


# The task

task: center_c2_aperture
instrument: TEM
description: 'Centre the C2 condenser aperture on the beam axis of the TEM twin (AutoScript, TemMicroscopeClient, port 7524).

  '
start_state: 'Set by mlm3.skills.prepare(m, "center_c2_aperture", seed): specimen Au_on_holey_carbon, magnification ~20 kx,
  stage at a seeded x, y (z = 0, no tilt), beam controls (intensity, spot size, beam shift, image shift, beam tilt) at the
  twin defaults, the seed''s column misalignment at level "slight", and the C2 aperture off centre by the seed''s full draw.
  The beam runs on the C2 lens axis, so the aperture position at which the beam centre does not move when the intensity (C2
  excitation) changes is the centred one.

  '
params: {}
success: 'After run() returns, the twin''s hidden metric c2Aperture (distance of the C2 aperture from its centred position)
  must be < 0.01. The skill never sees this metric.

  '
returns: 'A dict; include diagnostics you measured yourself (e.g. final beam-centre shift between spread and converged beam,
  number of iterations, final C2 aperture position).

  '
hints: "- The classical procedure: converge the beam (small spot) and centre it on the screen with beam shift; spread the\n\
  \  beam (change optics.intensity) and centre the spread disc with the C2 aperture position; repeat until the\n  beam centre\
  \ stays put while the intensity changes (\"the beam breathes concentrically\").\n- Measure the lit-disc centroid on a camera\
  \ frame (threshold at a fraction of the high percentile, take the mean\n  pixel position; check that a beam is visible at\
  \ all).\n- The C2 aperture position is a Point in metres; a probe step of about 2e-6 m gives a clear response. Build a 2x2\n\
  \  Jacobian (centroid shift per aperture step) at run time from two probe steps instead of assuming its sign,\n  scale or\
  \ rotation: they differ between seeds and instruments.\n- A spread disc partly outside the field or clipped by the aperture\
  \ gives a biased centroid; keep the spread\n  beam inside the field and limit each correction step. Keep the best position\
  \ seen and go back to it if a step\n  makes things worse.\n- Frames cost time (score = success / (1 + mean_time/300 s)):\
  \ use small frames (256-512 px) and short exposures.\n"
forbidden_calls:
- run_aperture_centering
- run_beam_centering
objective: maximise the challenge score = success rate / (1 + mean run seconds / 300) on seeds the skill has never seen. A
  failed seed costs far more than any speed-up, so reliability first; then fewer seconds (run time is almost exactly camera
  frames x ~1-2.5 s).


# Lessons from earlier runs

Lessons written by earlier factory runs (they may be incomplete; trust measurements over them).

## General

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

## This task

- Status: solved. 2-frame skill (v003/v004), 6/6 seeds, ~6.5 s, final metric 0.0004-0.002 vs tolerance 0.01.
  Run history: v001 full calibration (10-12 frames, 42 s), v002 default + verify (4 frames, 14 s), v003 one-shot (2 frames).
- Signal: D = centroid(spread disc) - centroid(converged disc), in hw units with y up.
  - D is linear in the C2 aperture offset and is zero at the centred aperture.
  - The seed's beam or column misalignment ("slight") did not bias it.
  - One frame cannot work: a single intensity cannot separate the beam-axis position from the aperture offset.
- Instrument properties (same on all seeds, about 20 kx, default spot size, BM_CETA 512 px):
  - Converged disc (r ≈ 0.12 hw) at intensity Is = 0.4723; spread disc (r ≈ 0.6 hw, still inside the field) at Il = 0.4440.
    The spread across seeds is ±0.0004. The default intensity 0.457 lies between them.
  - Lowering the intensity spreads the beam in this range. The radius model is r ≈ g·|I - Ix|.
  - Jacobian dD/d(aperture) ≈ diag(-0.00659, -0.00659) hw/µm. Off-diagonal terms are < 1.5 %, diagonal spread ~2 %.
    There is no rotation and the sign is negative on both axes.
  - Hidden metric ≈ 0.05 per µm of aperture offset, so the tolerance 0.01 ≈ 0.2 µm.
  - Required corrections on all seeds seen were ~6-7 µm.
- Error budget of the one-shot step:
  - The default-Jacobian step error is ≤ ~1.3 % of the step length, plus a ~0.025 µm bias that persists even after
    re-measurement.
  - A step < 8 µm therefore lands at ≤ ~0.1 µm (≤ half the tolerance).
- Procedure that works:
  1. Read I0 and the aperture position once.
  2. Measure the converged disc at Is and the spread disc at Il (same-side approach: write I - 0.004, then I).
     Compute D.
  3. Validity check: both frames ok (not edge, frac < 0.97), and the radius difference is ≥ 0.06 hw.
  4. Newton step Δa = -J_def⁻¹·D. If |Δa| < 8 µm, apply it and stop (2 frames).
  5. If |Δa| ≥ 8 µm, apply it, re-measure the pair, Broyden-update J, then take a blind final step once the estimated
     residual is < 0.5 µm. This path is untested so far (no seed needed it) (unconfirmed).
  6. Fallback (implemented, never triggered on any seed so far):
     - search intensities until a disc is visible, lowering the magnification if needed;
     - measure the radius slope;
     - choose a pair with r ≈ 0.12 and r ≤ 0.6 hw, keeping the predicted spread disc inside 0.88 hw;
     - calibrate J from 2 µm probes (×4 if the response is weak, halved if a frame is invalid);
     - iterate with step limits, Broyden updates and revert-to-best.
  7. Restore the intensity to I0 (a single write).
- v001's full calibration also passed with large margin (error ~0.001). Use it to re-measure the defaults if the
  magnification, camera or instrument differs from the above.
- What did not help: trimming non-frame calls in v004 (6.6 s vs 6.5 s, within timing noise).
  A second measured pair after the first step reduced the error only marginally, because of the persistent bias.
