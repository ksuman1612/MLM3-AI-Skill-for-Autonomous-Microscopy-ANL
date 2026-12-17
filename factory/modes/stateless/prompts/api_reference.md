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
