# Task
name: eucentric_height
goal: 'Set the stage Z so that the specimen is at the eucentric height. The start is 100 kx with a hidden height
  error of tens of um and a misaligned column: the beam may be off the camera.'
success: abs(true height error) < 0.5 um
parameters: {}
time_limit_s: 180


## Microscope calls (AutoScript; `m` is the microscope passed to run)

from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point

- image: r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exposure_s); r.data (2D array, counts with shot
  noise); r.metadata.binary_result.pixel_size.x (m). size 512, 1024, 2048 or 4096. About 1 s at 512, 2 to 4 s at 1024.
  The camera clips at 8000 counts per native pixel times binning squared (binning = 4096 / size); exposure 0.001 to 10 s.
- focus: m.optics.focusing.tem.defocus (m, read and write). The reading is the lens setting, not the true defocus:
  the two differ by an unknown offset of several um that depends on the specimen height, so only changes of it carry meaning.
- stage: m.specimen.stage.position (.x .y .z in m, .a .b in rad); m.specimen.stage.absolute_move(StagePosition(x=, y=, z=, a=))
  with any subset of axes; m.specimen.stage.relative_move(StagePosition(...)) moves by an offset. Alpha tilt is limited to +-70 degrees.
- magnification: v = list(m.optics.magnification.available_values); m.optics.magnification.value = v[i]; v[i].nominal is the
  number; v[i].objective_lens_mode is "LM" in the low-magnification range. The field of view is about 3.0 um at 20 kx, 1.2 um at 50 kx, 0.6 um at 98 kx and 0.31 um at 190 kx.
- high tension: m.optics.acceleration_voltage.value (V).
- illumination, all read and write: m.optics.spot_size_index (1 = largest beam current); m.optics.intensity (C2 lens, 0 to 1; changes the size of the beam on the specimen);
  m.optics.deflectors.beam_shift = Point(x, y) (m, start offsets of order 1 um);
  m.optics.stigmators.condenser_stigmator = Point(x, y) (no unit, start errors of order 0.1 to 1);
  m.optics.aperture_mechanisms.C2.position = Point(x, y) (m, start errors of order 10 um; the reading at the start is not the error).
  Read a Point with .x and .y.
- objective stigmator: m.optics.stigmators.objective_stigmator (Point(x, y), read and write). About 6000 to 7000 nm of two-fold astigmatism
  per unit, with a response matrix that is not diagonal; steps of 0.01 are large.
- from about 125 kx, pictures are computed from the specimen's atoms: about 1 s for 512 px at 410 kx, 7 to 15 s from 660 kx.
- coordinates: specimen coordinates in nm are stage coordinates (1e9 * stage.position.x, .y). The image axes may be flipped or rotated
  against them, and the angle can change with magnification. In find_particles and raster_count
  x and y moves are exact. In the other tasks a move really travels only about 0.7 to 1.05 of the command, with backlash, and the
  reading does not show it: move as little as possible and measure real travel from the overlap of images. Nanoparticles are almost invisible in focus at 20 kx; they show at about 50 kx with about 1 um of defocus.

# Score
success rate / (1 + mean run time / 300 s), on seeds you have not seen.

# Lessons from earlier runs
Measurements of your own override them.

# General lessons

Sources: S = Suman's C2 factory, T = Tugba's raster count work, JB = Justin's eucentric height work, J = our own factory runs. Measured on the twin. True positions were used
only in development.

## Time and pictures
- Run time is almost only the number of pictures. A lens or aperture change costs well under 0.1 s. Exposure time costs almost nothing. 128 and 256 px
  come back as 512 px in the same time, 1024 px and more is slower. (S, J)
- Every picture must bring new information. One skill went from 11 to 5 pictures and one from 12 to 2, with every start still passing. (S)
- Build in what is the same on every start (lens crossover, response of a control) as a default, check it cheaply, and keep the full
  measurement as a fallback. (S)

## Measuring
- Measure the response of a control, with its sign, at run time, or start from a logged default and recalibrate when progress is poor. (S, J)
- One setting cannot separate the misalignment of the start from the quantity you want. Use two settings. (S)
- The same order of settings every time turns drift and lens history into a constant error. Approach each lens setting from the same side. (S)
- If the error stops shrinking from version to version, suspect the measurement (order, drift, clipped beam) before the control loop. (S)
- Turn the tolerance into your own units. A last step without a check is fine if the expected error is below half the tolerance. (S)

## Pictures
- Do not assume a normal start: the view may be empty, and the beam may be off centre, stretched or smaller than the picture. (J)
- The edge of the beam is not specimen detail. Use only the evenly lit area to measure the specimen. (J)
- An empty view (hole, vacuum) holds only shot noise: std / mean is about 1 / sqrt(mean counts). Test this before you fit anything. (T, J)
- Finding the lit area: smooth a little, background from the darkest 1 %, threshold at 15 to 20 % of the plateau, keep the largest region, fill
  holes. Reject it when it touches the border or fills the view. (S)
- Near crossover only a disc is lit; everything in the black corners is noise. Spread the beam, compare the corners with the centre, and set the exposure
  from the measured brightness. (T)
- Thresholds must follow the noise of the image (robust noise, MAD): about 5 sigma for a peak, 2.5 sigma for its region. Fixed contrast floors found
  55 % of the particles where noise-based ones found 98 %. (T)
- Small particles are almost invisible in focus. About 1 to 2 um of defocus makes them clear at 20 to 50 kx, about 16 um at 8.3 kx. (T, J)

## State of the microscope
- Other skills run before and after yours. Put back every setting you changed, except the one the task asks you to correct. A lens left changed by one skill
  made the next one fail. (J)
- If you cannot verify the result, put the microscope back and return "verified": False. (J)
- The defocus reading is 0 at every start and says nothing about the true focus. Use it only for relative steps. (rules of 17 Dec 2026)
- x and y moves are exact in find_particles and raster_count. In the other tasks the view moves only part of the way and the reading does not show it. (rules of
  17 Dec 2026)

# Eucentric height
- Works: tilt the stage by the same small angle to both sides, measure how far the picture moves between them, and change Z until it stays. Repeat with larger tilts.
  Check the sign of Z at run time.
- The start view may be almost black, because the beam is off the field. Spread the beam first and put the lens back at the end.
- Changing the height also changes the focus. Refocus, or correct the lens by the same amount, before comparing pictures.
- Tilting by a moves the picture sideways by (height error) x sin(a), along the same line as a stage Y move. Height is the only hidden quantity
  that couples tilt to picture shift. With the tilts read back: dz = |shift| x pixel size / (sin a2 - sin a1). (JB)
- The size of the shift gives no sign. For the sign, take one more picture after a small +Y step at the same tilt: the sign of the dot product of
  the two shift vectors is the sign of dz. Use only the direction of the step, never its size. (JB)
- The tilt has backlash: a reversing move loses a few hundredths of a degree. Read the tilt back after every move and compute with that. (JB)
- Tilt backlash is lost only when the tilt reverses direction. Two tilts approached from the same side lose nothing between them. (JB)
- Near the eucentric height the specimen is also near focus, and an in-focus image has almost no contrast, so image shifts are hard to measure
  there. Changing the objective defocus does not move the picture under stage tilt. (JB)
- A Z move also walks the view sideways, about 64 nm per um. (JB, unconfirmed under the rules of 17 Dec 2026)
- A shift larger than half the picture wraps around and reads as a small shift with a sharp peak. Work out the largest shift you can trust from
  the pixel size and the tilt; if the error may be larger, measure at a lower magnification, never a higher one. (JB)
- Judge the correlation peak before trusting a reading; on a weak or empty view move elsewhere. One clean reading confirmed by a second one is
  the only evidence of success. (JB)

Write the first version.

# Budget
Replies left, including this one: 10. Experiments you may still run: 2.