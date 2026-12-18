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

# Your experiment e01
```python
SKILL = {"name": "eucentric_height", "task": "eucentric_height", "instrument": "TEM",
         "description": "Measure illumination, contrast, tilt/Y/Z image shifts at 20 kx", "parameters": {}}
import time, math
import numpy as np
from scipy import ndimage as ndi
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition, Point


def corr(a, b):
    def prep(d):
        d = np.asarray(d, float)
        bg = ndi.gaussian_filter(d, 25)
        h = ndi.gaussian_filter(d, 1.0) / np.maximum(bg, 1.0) - 1
        h = np.clip(h, -5 * h.std(), 5 * h.std())
        w = np.hanning(d.shape[0])
        return (h - h.mean()) * np.outer(w, w)
    A, B = np.fft.fft2(prep(a)), np.fft.fft2(prep(b))
    X = B * np.conj(A)
    c = np.real(np.fft.ifft2(X / (np.abs(X) ** 0.5 + 1e-12)))
    n = c.shape[0]
    iy, ix = np.unravel_index(np.argmax(c), c.shape)
    q = (c[iy, ix] - np.median(c)) / (1.4826 * np.median(np.abs(c - np.median(c))) + 1e-12)
    return [int((ix + n // 2) % n - n // 2), int((iy + n // 2) % n - n // 2), round(float(q), 1)]


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    out = {"log": []}
    foc = m.optics.focusing.tem
    st = m.specimen.stage

    def grab(label, exp=0.5):
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, exp)
        d = np.asarray(r.data, float)
        k = d.reshape(4, 128, 4, 128).mean(axis=(1, 3))
        c = d[128:384, 128:384]
        hp = ndi.gaussian_filter(c, 1) / np.maximum(ndi.gaussian_filter(c, 25), 1) - 1
        p = st.position
        out["log"].append([label, round(time.time() - t0, 1), int(d.mean()), int(k.min()), int(k.max()),
                           round(float(hp.std()), 4), round(math.degrees(p.a), 3), round(p.z * 1e6, 2)])
        out["px_nm"] = r.metadata.binary_result.pixel_size.x * 1e9
        return d, k

    v = list(m.optics.magnification.available_values)
    out["mags"] = [[i, int(x.nominal), str(x.objective_lens_mode)[-4:]] for i, x in enumerate(v)]
    i0 = float(m.optics.intensity)
    out["i0"] = i0
    out["spot"] = int(m.optics.spot_size_index)
    bs = m.optics.deflectors.beam_shift
    out["beam_shift"] = [bs.x, bs.y]
    p = st.position
    out["stage0"] = [p.x, p.y, p.z, p.a]
    out["def0"] = float(foc.defocus)
    old = m.optics.magnification.value
    grab("start100k")
    sel = min([i for i, x in enumerate(v) if "LM" not in str(x.objective_lens_mode)],
              key=lambda i: abs(v[i].nominal - 20000))
    m.optics.magnification.value = v[sel]
    out["sel"] = sel
    best = None
    for di in (0.0, -0.1, 0.1, 0.2, 0.35):
        iv = i0 + di
        if not 0 <= iv <= 1:
            continue
        m.optics.intensity = iv
        d, k = grab("I%.3f" % iv)
        s = k.min() / max(k.max(), 1.0) if k.mean() > 100 else 0
        out.setdefault("blocks", []).append([round(iv, 3), [[int(x) for x in row] for row in k]])
        if best is None or s > best[0]:
            best = (s, iv)
    m.optics.intensity = best[1]
    out["I_used"] = best[1]
    ref, _ = grab("ref")
    sh = out["shifts"] = {}
    for df in (-4e-6, 4e-6):
        foc.defocus = out["def0"] + df
        d, _ = grab("df%+.0f" % (df * 1e6))
        sh["df%+.0f" % (df * 1e6)] = corr(ref, d)
    foc.defocus = out["def0"]

    def tilt(deg):
        st.absolute_move(StagePosition(a=math.radians(deg)))

    for a in (0.5, 1.0, 2.0):
        tilt(a)
        d, _ = grab("tilt%.1f" % a)
        sh["ref->tilt%.1f" % a] = corr(ref, d)
        last = d
    st.relative_move(StagePosition(y=3e-7))
    d, _ = grab("y+300nm")
    sh["tilt2->y+300nm"] = corr(last, d)
    tilt(0.0)
    b0, _ = grab("back0")
    sh["ref->back0(with y)"] = corr(ref, b0)
    for dz in (5e-6, -10e-6):
        st.relative_move(StagePosition(z=dz))
        d, _ = grab("z%+.0f" % (dz * 1e6))
        sh["z%+.0f" % (dz * 1e6)] = corr(b0, d)
        b0 = d
        tilt(0.5)
        e, _ = grab("z tilt0.5")
        sh["z%+.0f tilt0->0.5" % (dz * 1e6)] = corr(d, e)
        tilt(0.0)
    tm = time.time()
    tilt(10.0)
    out["t_tilt10"] = round(time.time() - tm, 2)
    tilt(0.0)
    m.optics.intensity = i0
    m.optics.magnification.value = old
    out["t"] = round(time.time() - t0, 1)
    return out

```

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 11.1 s, score 0.000
seed 1: FAIL, 11.0 s, 18 images, check {"start_um": 14.798747162218206, "end_um": 9.798747162218206}
seed 2: FAIL, 11.3 s, 18 images, check {"start_um": -6.078914064634592, "end_um": -11.078914064634592}

--- seed 1 (FAIL): start {'eucentricZ_um': 14.798747162218206, 'defocus_nm': 14801.743454168602, 'beamShift': 0.020084276376175696}
returned: {"log": [["start100k", 1.1, 136532, 39353, 144790, 0.0544, 0.0, 0.0], ["I0.457", 1.8, 175690, 3, 1127980, 0.6621, 0.0, 0.0], ["I0.357", 2.3, 86456, 86383, 86622, 0.0044, 0.0, 0.0], ["I0.557", 2.8, 184079, 175896, 185058, 0.004, 0.0, 0.0], ["I0.657", 3.2, 37111, 37079, 37187, 0.0062, 0.0, 0.0], ["I0.807", 3.7, 11110, 11099, 11133, 0.0082, 0.0, 0.0], ["ref", 4.2, 86454, 86388, 86612, 0.0056, 0.0, 0.0], ["df-4", 4.7, 85405, 85339, 85566, 0.0035, 0.0, 0.0], ["df+4", 5.3, 87520, 87456, 87688, 0.0053, 0.0, 0.0], ["tilt0.5", 5.9, 86453, 86386, 86622, 0.0044, 0.5, 0.0], ["tilt1.0", 6.6, 86455, 86377, 86622, 0.0045, 1.0, 0.0], ["tilt2.0", 7.3, 86474, 86387, 86606, 0.0046, 2.0, 0.0], ["y+300nm", 7.9, 86495, 86385, 86621, 0.0047, 2.0, 0.0], ["back0", 8.6, 86452, 86371, 86615, 0.0045, 0.037, 0.0], ["z+5", 9.2, 87821, 87735, 87959, 0.0055, 0.037, 5.0], ["z tilt0.5", 9.9, 87831, 87734, 87968, 0.0054, 0.442, 5.0], ["z-10", 10.6, 85123, 85055, 85293, 0.0032, 0.058, -5.0], ["z tilt0.5", 11.2, 85122, 85054, 85301, 0.0033, 0.462, -5.0]], "mags": [[0, 8300, "HM"], [1, 11000, "HM"], [2, 14000, "HM"], [3, 17500, "HM"], [4, 21500, "HM"], [5, 28500, "HM"], [6, 36000, "HM"], [7, 46000, "HM"], [8, 59000, "HM"], [9, 74000, "HM"], [10, 94000, "HM"], [11, 120000, "HM"], [12, 150000, "HM"], [13, 190000, "HM"], [14, 245000, "HM"], [15, 320000, "HM"], [16, 410000, "HM"], [17, 530000, "HM"], [18, 660000, "HM"], [19, 830000, "HM"], [20, 1050000, "HM"], [21, 1350000, "HM"], [22, 1700000, "HM"], [23, 2100000, "HM"], [24, 2700000, "HM"], [25, 2950000, "HM"], [26, 2300000, "HM"], [27, 1800000, "HM"], [28, 1450000, "HM"], [29, 1150000, "HM"], [30, 870000, "HM"], [31, 690000, "HM"], [32, 540000, "HM"], [33, 420000, "HM"], [34, 340000, "HM"], [35, 275000, "HM"], [36, 215000, "HM"], [37, 160000, "HM"], [38, 125000, "HM"], [39, 98000, "HM"], [40, 77000, "HM"], [41, 62000, "HM"], [42, 50000, "HM"], [43, 20000, "HM"], [44, 15000, "HM"], [45, 7300, "HM"]], "i0": 0.457138, "spot": 3, "beam_shift": [0.0, 0.0], "stage0": [4.7286498801026886e-08, 1.8018547853037414e-06, 0.0, 0.0], "def0": 0.0, "px_nm": 5.87206793, "sel": 43, "blocks": [[0.457, [[3, 3, 3, 3], [3, 291330, 748731, 3], [3, 642967, 1127980, 3], [3, 3, 3, 3]]], [0.357, [[86385, 86409, 86417, 86434], [86409, 86440, 86455, 86620], [86398, 86421, 86467, 86622], [86383, 86411, 86410, 86617]]], [0.557, [[175896, 184607, 184624, 183415], [184590, 184681, 184695, 185036], [184576, 184617, 184697, 185052], [184529, 184585, 184611, 185058]]], [0.657, [[37081, 37089, 37096, 37116], [37088, 37100, 37109, 37187], [37083, 37084, 37114, 37181], [37079, 37089, 37107, 37179]]], [0.807, [[11104, 11104, 11108, 11110], [11103, 11105, 11106, 11133], [11103, 11106, 11108, 11127], [11099, 11103, 11108, 11132]]]], "I_used": 0.35713799999999996, "shifts": {"df-4": [0, 0, 215.7], "df+4": [0, 0, 334.1], "ref->tilt0.5": [-22, 2, 255.4], "ref->tilt1.0": [-44, 5, 271.4], "ref->tilt2.0": [-87, 9, 187.9], "tilt2->y+300nm": [-41, 4, 274.1], "ref->back0(with y)": [-43, 5, 268.6], "z+5": [-35, -39, 307.0], "z+5 tilt0->0.5": [-24, 3, 320.2], "z-10": [69, 79, 196.9], "z-10 tilt0->0.5": [-12, 1, 152.5]}, "t_tilt10": 0.05, "t": 11.6}
images in order (true values from the twin, which the skill cannot see):
  {"eucentricZ_um": 14.799, "defocus_nm": 14801.737, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 136532.6, "contrast": 0.2606}
  {"eucentricZ_um": 14.799, "defocus_nm": 14801.738, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 175690.5, "contrast": 3.2392}
  {"eucentricZ_um": 14.799, "defocus_nm": 14801.739, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 86456.5, "contrast": 0.0202}
  {"eucentricZ_um": 14.799, "defocus_nm": 14801.741, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 184079.9, "contrast": 0.0579}
  {"eucentricZ_um": 14.799, "defocus_nm": 14801.737, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 37111.8, "contrast": 0.0226}
  {"eucentricZ_um": 14.799, "defocus_nm": 14801.74, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 11110.5, "contrast": 0.0295}
  {"eucentricZ_um": 14.799, "defocus_nm": 14801.748, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 86454.9, "contrast": 0.0204}
  {"eucentricZ_um": 14.799, "defocus_nm": 10795.746, "beamShift": 0.02, "size": 512, "lens_nm": -4000, "stage_xy_um": [0.05, 1.8], "mean": 85405.4, "contrast": 0.0139}
  {"eucentricZ_um": 14.799, "defocus_nm": 18801.742, "beamShift": 0.02, "size": 512, "lens_nm": 4000, "stage_xy_um": [0.05, 1.8], "mean": 87520.1, "contrast": 0.0248}
  {"eucentricZ_um": 14.799, "defocus_nm": 14795.755, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 86453.8, "contrast": 0.0189}
  {"eucentricZ_um": 14.799, "defocus_nm": 14795.747, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 86455.6, "contrast": 0.0178}
  {"eucentricZ_um": 14.799, "defocus_nm": 14795.765, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 86474.9, "contrast": 0.0155}
  {"eucentricZ_um": 14.799, "defocus_nm": 14795.772, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 2.1], "mean": 86495.9, "contrast": 0.0171}
  {"eucentricZ_um": 14.799, "defocus_nm": 14795.781, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 2.1], "mean": 86452.1, "contrast": 0.0183}
  {"eucentricZ_um": 19.799, "defocus_nm": 19795.78, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 2.1], "mean": 87821.8, "contrast": 0.0184}
  {"eucentricZ_um": 19.799, "defocus_nm": 19795.783, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 2.1], "mean": 87831.9, "contrast": 0.0191}
  {"eucentricZ_um": 9.799, "defocus_nm": 9795.79, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 2.1], "mean": 85123.8, "contrast": 0.0135}
  {"eucentricZ_um": 9.799, "defocus_nm": 9795.777, "beamShift": 0.02, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 2.1], "mean": 85122.2, "contrast": 0.0152}

--- seed 2 (FAIL): start {'eucentricZ_um': -6.078914064634592, 'defocus_nm': -6075.908930853279, 'beamShift': 0.021209634915576314}
returned: {"log": [["start100k", 1.0, 99337, 99295, 99401, 0.0312, 0.0, 0.0], ["I0.457", 1.6, 250728, 3, 1153411, 0.6655, 0.0, 0.0], ["I0.357", 2.1, 81095, 81077, 81117, 0.0027, 0.0, 0.0], ["I0.557", 2.6, 201995, 192732, 203324, 0.0019, 0.0, 0.0], ["I0.657", 3.1, 38700, 38687, 38709, 0.0037, 0.0, 0.0], ["I0.807", 3.6, 11363, 11359, 11366, 0.0066, 0.0, 0.0], ["ref", 4.2, 81090, 81079, 81113, 0.0028, 0.0, 0.0], ["df-4", 4.7, 80141, 80119, 80166, 0.003, 0.0, 0.0], ["df+4", 5.3, 82099, 82081, 82118, 0.0024, 0.0, 0.0], ["tilt0.5", 6.1, 81106, 81082, 81122, 0.0027, 0.5, 0.0], ["tilt1.0", 6.7, 81100, 81081, 81116, 0.0027, 1.0, 0.0], ["tilt2.0", 7.4, 81114, 81099, 81136, 0.0026, 2.0, 0.0], ["y+300nm", 8.0, 81119, 81105, 81133, 0.0026, 2.0, 0.0], ["back0", 8.7, 81112, 81094, 81128, 0.0027, 0.044, 0.0], ["z+5", 9.4, 82353, 82338, 82374, 0.0024, 0.044, 5.0], ["z tilt0.5", 10.0, 82360, 82341, 82383, 0.0024, 0.458, 5.0], ["z-10", 10.7, 79932, 79917, 79943, 0.0029, 0.042, -5.0], ["z tilt0.5", 11.4, 79915, 79898, 79938, 0.0029, 0.45, -5.0]], "mags": [[0, 8300, "HM"], [1, 11000, "HM"], [2, 14000, "HM"], [3, 17500, "HM"], [4, 21500, "HM"], [5, 28500, "HM"], [6, 36000, "HM"], [7, 46000, "HM"], [8, 59000, "HM"], [9, 74000, "HM"], [10, 94000, "HM"], [11, 120000, "HM"], [12, 150000, "HM"], [13, 190000, "HM"], [14, 245000, "HM"], [15, 320000, "HM"], [16, 410000, "HM"], [17, 530000, "HM"], [18, 660000, "HM"], [19, 830000, "HM"], [20, 1050000, "HM"], [21, 1350000, "HM"], [22, 1700000, "HM"], [23, 2100000, "HM"], [24, 2700000, "HM"], [25, 2950000, "HM"], [26, 2300000, "HM"], [27, 1800000, "HM"], [28, 1450000, "HM"], [29, 1150000, "HM"], [30, 870000, "HM"], [31, 690000, "HM"], [32, 540000, "HM"], [33, 420000, "HM"], [34, 340000, "HM"], [35, 275000, "HM"], [36, 215000, "HM"], [37, 160000, "HM"], [38, 125000, "HM"], [39, 98000, "HM"], [40, 77000, "HM"], [41, 62000, "HM"], [42, 50000, "HM"], [43, 20000, "HM"], [44, 15000, "HM"], [45, 7300, "HM"]], "i0": 0.457138, "spot": 3, "beam_shift": [0.0, 0.0], "stage0": [-9.535514630027345e-07, -7.936761566162731e-07, 0.0, 0.0], "def0": 0.0, "px_nm": 5.87206793, "sel": 43, "blocks": [[0.457, [[3, 3, 3, 3], [3, 1153411, 860608, 3], [3, 1063988, 933605, 3], [3, 3, 3, 3]]], [0.357, [[81079, 81082, 81080, 81079], [81077, 81096, 81091, 81091], [81087, 81114, 81105, 81103], [81101, 81113, 81117, 81109]]], [0.557, [[201551, 203243, 203255, 195029], [203261, 203285, 203280, 203277], [203244, 203312, 203318, 203295], [203208, 203315, 203324, 192732]]], [0.657, [[38690, 38687, 38693, 38698], [38699, 38709, 38697, 38693], [38698, 38705, 38704, 38703], [38707, 38708, 38700, 38707]]], [0.807, [[11364, 11365, 11361, 11361], [11365, 11361, 11362, 11359], [11362, 11363, 11360, 11364], [11360, 11362, 11364, 11366]]]], "I_used": 0.35713799999999996, "shifts": {"df-4": [0, 0, 150.5], "df+4": [0, 0, 48.1], "ref->tilt0.5": [9, -1, 115.3], "ref->tilt1.0": [18, -2, 113.7], "ref->tilt2.0": [36, -4, 106.3], "tilt2->y+300nm": [-39, 4, 79.7], "ref->back0(with y)": [-39, 4, 84.7], "z+5": [-35, -39, 24.4], "z+5 tilt0->0.5": [1, 0, 10.5], "z-10": [69, 78, 30.7], "z-10 tilt0->0.5": [13, -2, 109.9]}, "t_tilt10": 0.04, "t": 11.9}
images in order (true values from the twin, which the skill cannot see):
  {"eucentricZ_um": -6.079, "defocus_nm": -6075.903, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.79], "mean": 99337.4, "contrast": 0.0481}
  {"eucentricZ_um": -6.079, "defocus_nm": -6075.897, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.79], "mean": 250728.2, "contrast": 2.655}
  {"eucentricZ_um": -6.079, "defocus_nm": -6075.887, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.79], "mean": 81095.8, "contrast": 0.0132}
  {"eucentricZ_um": -6.079, "defocus_nm": -6075.898, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.79], "mean": 201996.0, "contrast": 0.0762}
  {"eucentricZ_um": -6.079, "defocus_nm": -6075.906, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.79], "mean": 38700.4, "contrast": 0.0158}
  {"eucentricZ_um": -6.079, "defocus_nm": -6075.906, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.79], "mean": 11363.0, "contrast": 0.0246}
  {"eucentricZ_um": -6.079, "defocus_nm": -6075.899, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.79], "mean": 81090.7, "contrast": 0.013}
  {"eucentricZ_um": -6.079, "defocus_nm": -10081.894, "beamShift": 0.021, "size": 512, "lens_nm": -4000, "stage_xy_um": [-0.95, -0.79], "mean": 80141.9, "contrast": 0.0175}
  {"eucentricZ_um": -6.079, "defocus_nm": -2075.886, "beamShift": 0.021, "size": 512, "lens_nm": 4000, "stage_xy_um": [-0.95, -0.79], "mean": 82099.7, "contrast": 0.0088}
  {"eucentricZ_um": -6.079, "defocus_nm": -6081.879, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.79], "mean": 81106.8, "contrast": 0.0127}
  {"eucentricZ_um": -6.079, "defocus_nm": -6081.88, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.79], "mean": 81100.3, "contrast": 0.0124}
  {"eucentricZ_um": -6.079, "defocus_nm": -6081.892, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.79], "mean": 81114.1, "contrast": 0.012}
  {"eucentricZ_um": -6.079, "defocus_nm": -6081.886, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.49], "mean": 81119.7, "contrast": 0.0108}
  {"eucentricZ_um": -6.079, "defocus_nm": -6081.888, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.49], "mean": 81112.9, "contrast": 0.0115}
  {"eucentricZ_um": -1.079, "defocus_nm": -1081.9, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.49], "mean": 82353.7, "contrast": 0.0085}
  {"eucentricZ_um": -1.079, "defocus_nm": -1081.893, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.49], "mean": 82360.4, "contrast": 0.0084}
  {"eucentricZ_um": -11.079, "defocus_nm": -11081.891, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.49], "mean": 79932.3, "contrast": 0.0112}
  {"eucentricZ_um": -11.079, "defocus_nm": -11081.886, "beamShift": 0.021, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.49], "mean": 79915.9, "contrast": 0.014}

Write the first version.

# Budget
Replies left, including this one: 9. Experiments you may still run: 1.