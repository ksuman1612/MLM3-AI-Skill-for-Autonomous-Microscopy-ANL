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

- (Built-in general lessons shipped with the factory, curated from the development runs of 2026-12-16 on the
  Titan twin. Task-independent; measurements in a run override them.)
- Frame cost: one BM_CETA camera frame takes about 1.5-2.5 s on the twin (up to ~4 s when the machine is busy).
  Size and exposure do not change it: 128 and 256 px requests still return 512x512 frames in the same time, and
  exposure 0.02-0.1 s costs the same; only 1024 px is slower (~3.5 s). Everything else (setting lenses, apertures,
  reading values) is ~0.02-0.07 s per call. Run time is therefore almost exactly frames x ~1.7 s; the score
  (success / (1 + seconds/300)) rewards fewer frames, never cheaper frames.
- Frame economy (measured on the first task: a working 11-frame skill was cut to 5 frames, 10/10 seeds, 2x faster):
  - Every frame must carry new information. Before keeping a frame that only guards against something (drift,
    a re-calibration), check in the logs whether that thing is ever large enough to matter.
  - Quantities that come out the same on every seed (instrument properties such as a lens crossover, slope or a
    Jacobian, as opposed to the seed's misalignment) can be built in as defaults and checked cheaply in the run,
    with the full measurement kept only as a fallback when the check disagrees.
  - Reuse the frames you already have: the first frame of a run often already fixes a quantity you would
    otherwise measure separately.
  - Convergence target: one measured correction plus one blind final step is often enough when the model is
    linear and the defaults are good.
- Mechanism positions such as `aperture_mechanisms.<name>.position` (Point in metres) are set exactly; no backlash
  was seen on the aperture.
- Noise vs drift: consecutive frames in one sweep agree to ~1e-4-3e-4 of the field half-width (hw), but frames at
  identical settings taken at different times or after different setting histories differ by ~3e-3-5e-3 hw. This
  is drift or hysteresis, not shot noise.
- Consequence for any differential measurement (signal = image at setting B minus image at setting A): a fixed
  measurement order (always A then B) turns drift or hysteresis into a constant bias. The controller then converges
  cleanly (tiny fit residual) to the wrong point. This was the hardest problem of the first task and cost 4-8
  iterations to find from scratch.
- Fixes that worked (confirmed on 17 seeds):
  - Approach every lens setting from the same side (e.g. write value + small offset, then the value), so the
    history is identical in every frame. This was the fix that mattered: with it, A1 and A2 of an A-B-A sequence
    agreed to ~1e-5 hw within a run (drift over a few seconds is negligible), and plain A-B pairs then worked
    equally well on 10 fresh seeds with fewer frames.
  - Symmetric A-B-A sequences (signal = f(B) - mean(f(A1), f(A2))) cancel linear drift and A2 - A1 reports it.
    Use them only if A2 - A1 is actually comparable to the signal; otherwise they cost a frame for nothing.
  - Cache the last written value and skip redundant writes.
- If the error stops shrinking across versions, suspect the measurement (order, drift, history, lever arm, image
  artefacts) before the controller or the image-analysis details. A better edge model (circle fit instead of a mask
  centroid) did not help when the real cause was drift.
- Robust lit-region analysis (beam disc or bright feature):
  - Gaussian-smooth the frame (sigma ~1) and take the background as the 1st percentile.
  - Set the plateau as the median of the >50 % region and the threshold at 15-20 % of the plateau.
  - Keep the largest blob and fill its holes.
  - Reject the frame if nothing is visible (max - bg < 0.5 max), the blob touches the edge, or it covers > 97 % of
    the frame. A clipped region biases the centroid.
  - Report positions in hw units with y up (x right, field -1..1).
- Jacobians: do not assume a sign or scale you have not measured. Either calibrate at run time from probe steps,
  or, if the logs show it is the same on every seed, use it as a default and calibrate only when a step
  makes poor progress. Refine with Broyden rank-1 updates after each real move (only for moves well above the
  noise), limit each step, keep the best point, and revert with a halved step limit on failure or worsening.
- When the estimated residual is far below the success tolerance, a final step without re-measuring saves a full
  measurement.
- Restore any beam settings you changed (e.g. intensity) at the end.
- Print measured values for each frame and iteration; the log is the main source of diagnosis.

## This task

(none yet)
