## Microscope calls (AutoScript; `m` is the microscope passed to run)

from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point

- image: r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, exposure_s); r.data (2D array, counts with shot
  noise); r.metadata.binary_result.pixel_size.x (m). size 512, 1024, 2048 or 4096. About 1 s at 512, 2 to 4 s at 1024.
- focus: m.optics.focusing.tem.defocus (m, read and write). The reading is the lens setting, not the true defocus:
  the two differ by an unknown offset of several um that depends on the specimen height, so only changes of it carry meaning.
- stage: m.specimen.stage.position (.x .y .z in m, .a .b in rad); m.specimen.stage.absolute_move(StagePosition(x=, y=, z=, a=))
  with any subset of axes. Alpha tilt is limited to +-70 degrees.
- magnification: v = list(m.optics.magnification.available_values); m.optics.magnification.value = v[i]; v[i].nominal is the
  number. The field of view is about 3.0 um at 20 kx, 1.2 um at 50 kx, 0.6 um at 98 kx and 0.31 um at 190 kx.
- high tension: m.optics.acceleration_voltage.value (V).
- illumination: m.optics.intensity (C2 lens, 0 to 1); m.optics.deflectors.beam_shift = Point(x, y) (m);
  m.optics.stigmators.condenser_stigmator = Point(x, y); m.optics.aperture_mechanisms.C2.position = Point(x, y).
- objective stigmator: m.optics.stigmators.objective_stigmator (Point(x, y), read and write). Calibrated units: about
  6000 to 7000 nm of two-fold astigmatism per unit, with a response matrix that is not diagonal; steps of 0.01 are large.
- From about 125 kx frames are computed as exit wave x contrast transfer function: about 1 s per 512 px frame at 410 kx,
  7 to 15 s from 660 kx.
