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

task: eucentric_height
instrument: TEM
description: 'Set the stage Z of the TEM twin (AutoScript, TemMicroscopeClient, port 7524) so that the specimen is at the
  eucentric height: the height at which tilting the stage does not move the image.

  '
start_state: 'Set by mlm3.skills.prepare(m, "eucentric_height", seed): specimen Au_on_holey_carbon, magnification ~100 kx,
  stage at a seeded x, y with z = 0 and no tilt, beam controls at the twin defaults, the seed''s column misalignment at level
  "slight", and a hidden eucentric-height error of several um (the organisers give 5-15 um), either sign.

  '
params: {}
success: 'After run() returns, the twin''s hidden metric eucentricZ_um (remaining height error) must satisfy abs(eucentricZ_um)
  < 0.5. The skill never sees this metric.

  '
returns: 'A dict; include diagnostics you measured yourself (e.g. the measured height errors, tilts actually reached, Z moves
  made, and whether a re-measurement agreed).

  '
hints: "- Working principle: tilting the stage by alpha moves the image of a specimen at height error dz sideways by\n  about\
  \ dz * sin(alpha). Images at two tilts a1, a2 shift by dz * (sin a2 - sin a1); phase correlation measures the\n  shift and\
  \ the pixel size (image metadata) turns it into dz. The size of the shift gives |dz|; for the sign,\n  relate the tilt shift\
  \ to the image shift of a small known stage move, or measure again after a trial Z step.\n- The stage has backlash: a commanded\
  \ tilt or move is not reached exactly. Read the position back after every\n  move and compute with the real values.\n- A\
  \ shift larger than about half the frame wraps round and reads as a small, confident shift. Work out the\n  largest trustworthy\
  \ shift from the pixel size and the tilt; if the error may be larger, measure at a lower\n  magnification (wider field)\
  \ first.\n- A weak or empty view (a hole in the film) gives no clean correlation: judge the correlation peak before\n  trusting\
  \ a reading. If the beam does not light the field, spread it (optics.intensity) first.\n- Return the tilt to 0 at the end.\
  \ Frames and stage moves cost time (score = success / (1 + mean_time/300 s)).\n"
forbidden_calls:
- run_eucentric_height
- run_auto_eucentric
- auto_eucentric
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
