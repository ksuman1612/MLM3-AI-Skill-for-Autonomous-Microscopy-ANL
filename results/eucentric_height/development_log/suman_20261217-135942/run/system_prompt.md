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
- Frame cost: one BM_CETA frame takes about 1.5-4 s on the twin, depending on server load (~2-2.5 s on the autofocus run).
  - Size and exposure do not change the cost: 128 and 256 px requests still return 512x512 frames in the same time,
    and exposure 0.02-0.2 s costs the same. Only 1024 px is slower.
  - Other calls (lens, aperture, reads) cost ~0.02-0.07 s each. Run time is almost exactly frames x frame time plus ~0.5-1 s.
  - Removing redundant reads, writes or CPU work gives < 0.005 score. Only cutting frames pays.
- Frame economy (confirmed on three tasks: 11 -> 5, 12 -> 2 and 5 -> 1 frames, every seed passing):
  - Every frame must carry new information. Drop guard frames whose effect the logs show is never large enough to matter.
  - Instrument properties come out the same on every seed (lens crossover, intensity pair, Jacobian scale and rotation,
    estimator bias). Build them in as defaults, check them cheaply in the run, and keep the full measurement as a fallback.
  - Ladder that worked, in 3-5 versions:
    1. A robust full-calibration version that logs every instrument quantity.
    2. Defaults, one measured correction, a verification and a blind step.
    3. A one-shot correction when the logged error budget allows it.
  - Reuse frames you already have. The first measured pair usually fixes the correction directly.
- Error budget: infer the hidden metric's scale from the logs (metric value vs your own measured offset). Then:
  - Reconstruct each seed's true offset as final readback minus the final metric. Compare it with every logged estimate
    to get the estimator's bias and spread.
  - Convert the success tolerance into your own units. Accept a blind or one-shot step when the residual
    (default-model error x step length, plus bias spread) is ≤ half the tolerance.
- Sign ambiguity: an unsigned estimator (|x|) becomes signed from a single frame after a known jump larger than the whole
  start-state range of x.
- Constant bias: a symmetric +S/-S pair cancels it in the difference ((E+ - E-)/2). Do not fit a scale from the sum.
  A fitted scale near 1 absorbs the bias and then multiplies a ~1 % error into the result.
- Estimators can return confident-looking false values in their weak-signal regime. Move the setting deliberately into
  the regime where the estimator is reliable, and gate on a quality score (e.g. correlation) rather than trusting it.
- A differential signal with a single setting cannot separate a seed's beam or column misalignment from the quantity
  you want. You need at least two settings (two frames).
- Mechanism positions (`aperture_mechanisms.<name>.position`, Point, m) are set exactly; no backlash was seen.
- Noise vs drift and history:
  - Consecutive frames agree to ~1e-4-3e-4 of the field half-width (hw).
  - Frames at identical settings with different timing or setting history differ by ~3e-3-5e-3 hw.
  - A fixed A-then-B order turns this into a constant bias, and the controller converges cleanly to the wrong point.
  - Fix (17+ seeds): approach every setting from the same side (write value - eps, then value) and cache the last
    written value. Use A-B-A only if A2 - A1 is comparable to the signal.
  - Objective focus (defocus) showed no history effect at the nm level, so a single write is fine there.
- If the error stops shrinking across versions, suspect the measurement (order, drift, history, clipping, estimator bias)
  before the controller.
- Lit-region analysis (beam disc or bright feature), confirmed on two tasks:
  - Gaussian-smooth (sigma 1); background = 1st percentile; plateau = median of the >50 % region; threshold 15-20 %.
  - Keep the largest blob and fill its holes.
  - Reject the frame if nothing is visible (max - bg < 0.5 max), the blob touches the edge, or it covers > 97 % of the field.
- Power spectra of 512 px frames: normalise by the mean, clip at ±5 MAD (tames strong particles), Hann window, FFT,
  radial average. `img.metadata.binary_result.pixel_size.x` gave a usable pixel size.
- Jacobians: never assume a sign or scale you have not measured. Calibrate from probe steps or use a logged default.
  - Refine with Broyden updates, only for moves well above the noise.
  - Limit each step, keep the best point, and revert with a halved step limit on worsening.
- Always keep a full-calibration fallback behind any fast default path. Trigger it on an invalid or weak frame or an
  implausible estimate.
- Restore changed beam settings in `finally`. Print per-frame measurements; the log is the main diagnosis tool.

## This task

(none yet)
