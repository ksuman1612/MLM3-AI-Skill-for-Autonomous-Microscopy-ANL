# Task
name: find_particles
goal: 'Find every particle whose equivalent diameter lies in size_nm [min, max] and whose aspect ratio (length /
  diameter) lies in aspect [min, max], within a 6 x 6 um box centred on the start position, in a powder of MgO cubes,
  Au spheres and ZnO needles. Return {''positions_nm'': [[x, y], ...]} in specimen coordinates (nm).'
success: F1 >= 0.6, a match being within half a particle size + 5 nm
parameters:
  size_nm: '[min, max]'
  aspect: '[min, max]'
time_limit_s: 400
starting_settings: 'Found by operating the twin by hand on starts 1 and 2 (ground truth was used to find them; a
  skill may use them as constants). Magnification 8300x (field 7.15 um) holds the whole box in one image, so no
  stage move is needed. C2 intensity 0.70 lights it evenly. Defocus about -16 um from focus is best: every particle
  of every material gets a closed dark outline with a white rim; at 4 um thick cubes break up, in focus most particles
  are invisible. One 2048 image, 1 s, is enough (3.5 nm per pixel). Detection: divide by a wide local mean, smooth
  by 0.5 pixel, threshold 5 robust sigma below the median, close 1 pixel, fill holes, label. This sees about 97
  % of all particles. Length and width from second moments, sqrt(12 * eigenvalue). Round (length/width < 1.5): edge
  = sqrt(area) - 5 nm, equivalent diameter 1.2407 * edge. Needles (ratio >= 2.6): (1.5 * width^2 * length)^(1/3).
  Image to specimen at 8300x: with u = (column - centre) * px, v = -(row - centre) * px and t = 276.5 degrees, x
  = x0 + u cos t + v sin t, y = y0 - u sin t + v cos t.'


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
- illumination, all read and write: m.optics.intensity (C2 lens, 0 to 1; changes the size of the beam on the specimen);
  m.optics.deflectors.beam_shift = Point(x, y) (m, start offsets of order 1 um);
  m.optics.stigmators.condenser_stigmator = Point(x, y) (no unit, start errors of order 0.1 to 1);
  m.optics.aperture_mechanisms.C2.position = Point(x, y) (m, start errors of order 10 um; the reading at the start is not the error).
  Read a Point with .x and .y.
- coordinates: specimen coordinates in nm are stage coordinates (1e9 * stage.position.x, .y). The image axes may be flipped or rotated
  against them, and the angle can change with magnification. The stage is imprecise: an x or y move really travels about 0.7 to 1.05
  of the command, at random, and the reading does not show it. The errors add up, so move as little as possible, and measure real
  travel from the overlap of images where it matters. Tilt and lens changes do not cause this. Nanoparticles are almost invisible in focus at 20 kx; they show at about 50 kx with about 1 um of defocus.

# Score
success rate / (1 + mean run time / 300 s), on seeds you have not seen.

For this task the hidden error of the stage at the start is taken out of the score: return positions as if stage.position at the start were exactly the centre of the view, and do not move the stage in x or y.

Write the first version.

# Budget
Replies left, including this one: 3. Experiments you may still run: 0. Reply with the complete skill in a ```python block.