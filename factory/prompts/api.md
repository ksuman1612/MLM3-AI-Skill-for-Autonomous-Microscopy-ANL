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
