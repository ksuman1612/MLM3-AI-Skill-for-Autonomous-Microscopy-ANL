# Task
name: tem_autofocus
goal: Bring the objective lens to focus (true defocus zero) in TEM imaging. The start defocus is 0.5 to 3 um, either
  sign, at 200 kx on gold particles on holey carbon.
success: abs(true defocus) < 50 nm
parameters: {}
time_limit_s: 60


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

# Autofocus
- Works: fit the rings of the power spectrum (Thon rings) at two or three known defocus steps, then go straight to focus; about 6 pictures. A sweep over many focus
  values also works but needs far more.
- A fit to pure noise can look acceptable. Most failures came from views over a hole. Test for an empty view first and move to specimen.
- SrTiO3, Si3N4 and steel still fail (0/3 starts each). Measured: the start view is empty, and the first material met from one start was
  32, 10 and 15 um away. Being on the material is not enough: placed there, the skill focused in 1 of 5 runs, cause unknown.
- Searches for material that failed on SrTiO3: one took the edge of its own beam for material, one ran out of time on a slow first
  image, one moved the stage in the wrong direction.

# Your experiment e01
```python
import time
import numpy as np
from scipy.ndimage import gaussian_filter1d
from autoscript_tem_microscope_client.enumerations import CameraType

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Experiment: ring profiles against defocus steps", "parameters": {}}


def wavelength_nm(volts):
    return 1.226426 / np.sqrt(volts * (1.0 + 0.978476e-6 * volts))


def profile(img, px_nm, nb):
    a = np.asarray(img, dtype=float)
    n = min(a.shape)
    a = a[:n, :n]
    w = np.hanning(n)
    a = (a - a.mean()) * np.outer(w, w)
    p = np.abs(np.fft.fftshift(np.fft.fft2(a))) ** 2
    f = np.fft.fftshift(np.fft.fftfreq(n, px_nm))
    k2 = f[:, None] ** 2 + f[None, :] ** 2
    kmax2 = (0.5 / px_nm) ** 2
    idx = (k2 / kmax2 * nb).astype(int)
    ok = idx < nb
    s = np.bincount(idx[ok], weights=p[ok], minlength=nb)
    c = np.bincount(idx[ok], minlength=nb)
    return (np.arange(nb) + 0.5) / nb * kmax2, s / np.maximum(c, 1)


def fit(k2, p, lam):
    y = np.log(p + 1e-9)
    y = y - gaussian_filter1d(y, len(y) / 12.0)
    use = np.arange(len(y)) >= max(2, len(y) // 25)
    grid = np.arange(300.0, 9000.0, 20.0)
    sc = []
    for d in grid:
        t = -np.cos(2 * np.pi * lam * d * k2)
        t = t - gaussian_filter1d(t, len(y) / 12.0)
        a = y[use] - y[use].mean()
        b = t[use] - t[use].mean()
        sc.append(float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum() + 1e-12)))
    sc = np.array(sc)
    i = int(np.argmax(sc))
    far = np.abs(grid - grid[i]) > 300
    j = int(np.argmax(np.where(far, sc, -9)))
    return [float(grid[i]), round(float(sc[i]), 3), float(grid[j]), round(float(sc[j]), 3)]


def run(microscope, **params):
    m = microscope
    foc = m.optics.focusing.tem
    d0 = foc.defocus
    volts = float(m.optics.acceleration_voltage.value)
    lam = wavelength_nm(volts)
    out = {"volts": volts, "d0": float(d0), "images": []}
    plan = [(0.0, 512, 1.0), (1.0, 512, 1.0), (3.0, 512, 1.0), (-1.0, 512, 1.0),
            (-3.0, 512, 1.0), (0.0, 512, 1.0), (0.0, 1024, 1.0), (3.0, 1024, 1.0)]
    try:
        for off, size, expo in plan:
            foc.defocus = d0 + off * 1e-6
            t = time.time()
            r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, expo)
            dt = time.time() - t
            a = np.asarray(r.data, dtype=float)
            px = float(r.metadata.binary_result.pixel_size.x) * 1e9
            k2, p = profile(a, px, 256)
            f = fit(k2, p, lam)
            nb = 64 if size == 512 else 96
            _, q = profile(a, px, nb)
            lg = np.log10(q + 1e-9)
            out["images"].append({
                "off_um": off, "size": size, "t": round(dt, 2), "px_nm": round(px, 4),
                "mean": round(float(a.mean()), 1), "std": round(float(a.std()), 1),
                "max": float(a.max()), "min": float(a.min()),
                "fit": f, "top": round(float(lg.max()), 2),
                "lp": " ".join(str(int(round(100 * (v - lg.min())))) for v in lg)})
    finally:
        foc.defocus = d0
    return out

```

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 6.4 s, score 0.000
seed 1: FAIL, 6.6 s, 8 images, check {"defocus_nm": 854.3975731522496}
seed 2: FAIL, 6.2 s, 8 images, check {"defocus_nm": -2541.5965242631864}

--- seed 1 (FAIL): start {'defocus_nm': 854.3927756432531}
returned: {"volts": 300000.0, "d0": 0.0, "images": [{"off_um": 0.0, "size": 512, "t": 0.62, "px_nm": 0.6087, "mean": 57889.0, "std": 2724.2, "max": 85649.0, "min": 32821.0, "fit": [880.0, 0.547, 1800.0, 0.499], "top": 11.84, "lp": "73 95 103 101 89 93 107 115 121 121 126 126 129 131 130 128 126 126 128 129 129 128 128 132 123 119 120 121 115 116 112 110 103 98 99 96 90 88 82 82 75 73 66 58 53 50 40 35 30 23 19 11 9 6 5 4 0 1 9 8 8 12 18 18"}, {"off_um": 1.0, "size": 512, "t": 0.47, "px_nm": 0.6087, "mean": 58897.0, "std": 3106.6, "max": 114013.0, "min": 26373.0, "fit": [1860.0, 0.809, 3700.0, 0.34], "top": 12.14, "lp": "166 179 178 170 151 144 154 161 170 167 172 169 169 169 163 156 149 139 131 122 109 92 74 51 22 2 4 29 47 70 82 91 98 104 110 114 113 115 114 116 112 109 104 95 89 80 66 56 40 22 8 0 4 12 22 36 51 57 62 70 74 79 82 84"}, {"off_um": 3.0, "size": 512, "t": 0.46, "px_nm": 0.6087, "mean": 61008.9, "std": 4533.5, "max": 258916.0, "min": 20811.0, "fit": [3880.0, 0.889, 7740.0, 0.294], "top": 12.9, "lp": "239 248 242 233 212 191 178 167 159 135 109 73 59 85 113 128 139 144 148 143 135 119 96 64 17 15 62 91 108 119 123 122 114 100 84 57 18 0 26 58 80 96 103 101 100 93 75 58 30 11 15 33 53 71 77 82 80 79 64 52 38 21 17 23"}, {"off_um": -1.0, "size": 512, "t": 0.49, "px_nm": 0.6087, "mean": 56894.7, "std": 1151.3, "max": 66457.0, "min": 48969.0, "fit": [420.0, 0.334, 780.0, 0.294], "top": 10.81, "lp": "37 19 17 6 1 0 7 6 11 8 12 15 14 19 20 23 28 18 22 28 26 26 28 32 30 28 33 37 32 36 37 36 33 39 38 39 39 41 41 42 44 46 45 43 44 46 43 47 47 46 48 47 46 47 47 48 48 49 45 47 45 48 48 46"}, {"off_um": -3.0, "size": 512, "t": 0.51, "px_nm": 0.6087, "mean": 55003.7, "std": 2942.7, "max": 99327.0, "min": 24042.0, "fit": [2160.0, 0.859, 4320.0, 0.248], "top": 12.07, "lp": "178 180 178 154 145 163 174 174 178 174 178 173 169 164 157 147 134 122 107 85 58 27 9 26 50 69 89 102 109 119 122 127 123 123 125 122 113 107 98 90 72 57 40 13 0 1 17 37 53 66 75 77 88 91 94 94 91 90 83 77 70 63 51 40"}, {"off_um": 0.0, "size": 512, "t": 0.47, "px_nm": 0.6087, "mean": 57892.3, "std": 2541.6, "max": 88326.0, "min": 34054.0, "fit": [880.0, 0.633, 1800.0, 0.431], "top": 11.81, "lp": "70 87 89 82 65 66 82 92 99 99 106 106 114 118 118 117 117 118 121 123 123 123 123 128 119 115 117 118 112 114 109 107 100 97 97 93 87 85 79 78 72 70 64 55 50 49 36 31 26 20 17 7 7 4 0 3 0 0 7 7 8 12 18 19"}, {"off_um": 0.0, "size": 1024, "t": 1.68, "px_nm": 0.3044, "mean": 14472.0, "std": 1260.7, "max": 25528.0, "min": 6703.0, "fit": [860.0, 0.886, 1720.0, 0.268], "top": 12.09, "lp": "124 129 143 161 169 176 176 182 187 182 184 181 173 169 161 152 137 118 92 59 20 21 57 91 115 129 144 152 158 161 165 162 160 156 148 142 128 114 94 70 37 5 12 43 71 88 105 115 119 123 130 128 128 128 120 113 102 90 74 55 34 14 0 13 30 46 62 73 80 86 90 90 95 90 88 80 77 70 58 47 34 26 13 14 15 21 30 40 50 55 61 64 67 68 65 63"}, {"off_um": 3.0, "size": 1024, "t": 1.46, "px_nm": 0.3044, "mean": 15229.4, "std": 1622.4, "max": 84921.0, "min": 4468.0, "fit": [3860.0, 0.908, 7720.0, 0.259], "top": 12.93, "lp": "261 256 218 182 109 154 181 178 134 69 147 173 156 95 90 155 168 142 59 112 158 158 116 46 130 155 146 85 71 136 153 126 48 94 138 142 100 34 109 138 127 70 51 116 131 105 33 69 110 112 77 15 82 110 97 49 29 85 97 76 15 46 83 85 53 5 55 81 72 28 14 61 75 53 7 25 63 65 35 3 36 59 51 19 8 41 53 37 5 17 44 47 28 0 22 44"}]}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 854.397, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 57889.0, "contrast": 0.0471}
  {"defocus_nm": 1860.384, "size": 512, "lens_nm": 1000, "stage_xy_um": [0.05, 1.8], "mean": 58897.0, "contrast": 0.0527}
  {"defocus_nm": 3860.386, "size": 512, "lens_nm": 3000, "stage_xy_um": [0.05, 1.8], "mean": 61008.9, "contrast": 0.0743}
  {"defocus_nm": -145.606, "size": 512, "lens_nm": -1000, "stage_xy_um": [0.05, 1.8], "mean": 56894.7, "contrast": 0.0202}
  {"defocus_nm": -2145.605, "size": 512, "lens_nm": -3000, "stage_xy_um": [0.05, 1.8], "mean": 55003.7, "contrast": 0.0535}
  {"defocus_nm": 860.385, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 57892.3, "contrast": 0.0439}
  {"defocus_nm": 860.393, "size": 1024, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 14472.0, "contrast": 0.0871}
  {"defocus_nm": 3860.402, "size": 1024, "lens_nm": 3000, "stage_xy_um": [0.05, 1.8], "mean": 15229.4, "contrast": 0.1065}

--- seed 2 (FAIL): start {'defocus_nm': -2541.565747385725}
returned: {"volts": 300000.0, "d0": 0.0, "images": [{"off_um": 0.0, "size": 512, "t": 0.5, "px_nm": 0.6087, "mean": 54628.2, "std": 3479.4, "max": 108135.0, "min": 19024.0, "fit": [2540.0, 0.896, 5080.0, 0.354], "top": 12.32, "lp": "184 196 183 158 171 186 184 180 184 178 178 168 161 154 140 117 91 56 20 24 55 82 101 116 125 132 134 138 134 131 129 122 108 92 73 52 30 2 0 24 46 69 81 92 97 102 106 109 105 99 89 81 68 50 33 16 2 6 22 40 50 63 72 78"}, {"off_um": 1.0, "size": 512, "t": 0.57, "px_nm": 0.6087, "mean": 55561.3, "std": 3095.5, "max": 96971.0, "min": 25577.0, "fit": [1520.0, 0.781, 3080.0, 0.396], "top": 12.06, "lp": "148 157 146 121 129 148 153 153 162 161 167 165 167 169 169 164 164 160 154 151 145 137 130 121 109 97 84 72 50 27 10 0 7 19 37 53 72 78 86 95 98 103 106 107 105 106 108 109 107 103 95 92 91 82 76 75 61 56 45 38 30 22 20 19"}, {"off_um": 3.0, "size": 512, "t": 0.52, "px_nm": 0.6087, "mean": 57481.0, "std": 2432.1, "max": 75340.0, "min": 37147.0, "fit": [740.0, 0.406, 1440.0, 0.333], "top": 11.58, "lp": "0 21 22 8 0 12 23 24 35 35 42 44 46 49 52 52 55 59 62 63 63 65 67 69 71 70 69 71 70 70 71 74 69 67 68 67 71 70 67 69 68 67 65 66 62 61 61 64 60 57 56 54 52 51 48 53 49 50 45 43 42 39 41 38"}, {"off_um": -1.0, "size": 512, "t": 0.49, "px_nm": 0.6087, "mean": 53731.9, "std": 3782.0, "max": 110864.0, "min": 14684.0, "fit": [3540.0, 0.917, 7060.0, 0.246], "top": 12.55, "lp": "210 222 207 181 198 207 197 185 182 167 150 124 100 74 70 96 125 139 148 155 154 148 139 125 104 69 28 9 46 79 103 118 121 123 123 117 111 94 66 37 0 12 44 73 84 96 104 108 103 96 83 66 47 27 22 32 48 67 75 80 83 81 79 72"}, {"off_um": -3.0, "size": 512, "t": 0.53, "px_nm": 0.6087, "mean": 51993.2, "std": 4221.9, "max": 120972.0, "min": 5597.0, "fit": [5540.0, 0.934, 5220.0, 0.187], "top": 12.81, "lp": "235 244 217 200 213 200 166 129 102 108 140 154 162 161 149 122 77 27 75 116 134 140 136 120 88 32 22 75 105 118 124 118 96 57 3 24 74 96 104 108 95 76 37 0 33 66 87 96 92 78 52 14 4 33 62 81 81 75 60 33 13 17 41 57"}, {"off_um": 0.0, "size": 512, "t": 0.55, "px_nm": 0.6087, "mean": 54636.2, "std": 3471.1, "max": 109053.0, "min": 20007.0, "fit": [2540.0, 0.896, 5080.0, 0.352], "top": 12.31, "lp": "182 193 181 155 168 184 182 178 182 176 175 166 160 152 138 115 91 55 18 22 51 80 98 113 121 129 132 136 132 129 127 120 106 92 75 53 30 0 1 21 43 64 79 90 94 100 105 106 103 98 88 79 67 50 33 18 2 3 21 37 47 60 71 76"}, {"off_um": 0.0, "size": 1024, "t": 1.3, "px_nm": 0.3044, "mean": 13646.2, "std": 1457.8, "max": 28580.0, "min": 4007.0, "fit": [2520.0, 0.904, 5060.0, 0.283], "top": 12.48, "lp": "197 196 216 214 197 167 98 75 140 168 179 172 144 90 48 121 156 170 167 143 94 30 104 146 163 163 141 98 26 89 136 152 154 137 98 24 72 122 144 147 133 98 29 53 105 129 133 119 86 31 31 85 112 119 109 82 30 14 66 94 104 98 74 29 1 50 80 90 86 69 31 0 36 66 80 79 63 33 0 20 54 70 70 57 30 1 11 42 59 63 54 32 6 9 32 50"}, {"off_um": 3.0, "size": 1024, "t": 1.21, "px_nm": 0.3044, "mean": 14371.1, "std": 1358.4, "max": 23159.0, "min": 7187.0, "fit": [480.0, 0.798, 940.0, 0.407], "top": 12.08, "lp": "79 82 106 122 131 139 146 153 159 163 168 172 171 177 180 182 182 184 184 180 181 182 176 173 171 169 161 156 150 141 132 119 110 96 80 61 38 16 0 10 31 51 65 81 90 100 108 111 116 122 126 126 128 130 129 130 129 126 123 121 118 116 110 107 100 95 90 82 74 68 58 48 39 27 17 11 4 6 6 12 25 31 37 44 49 56 61 63 67 69 71 76 76 76 74 76"}]}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": -2541.561, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 54628.2, "contrast": 0.0637}
  {"defocus_nm": -1535.559, "size": 512, "lens_nm": 1000, "stage_xy_um": [-0.95, -0.81], "mean": 55561.3, "contrast": 0.0557}
  {"defocus_nm": 464.431, "size": 512, "lens_nm": 3000, "stage_xy_um": [-0.95, -0.81], "mean": 57481.0, "contrast": 0.0423}
  {"defocus_nm": -3541.568, "size": 512, "lens_nm": -1000, "stage_xy_um": [-0.95, -0.81], "mean": 53731.9, "contrast": 0.0704}
  {"defocus_nm": -5541.572, "size": 512, "lens_nm": -3000, "stage_xy_um": [-0.95, -0.81], "mean": 51993.2, "contrast": 0.0812}
  {"defocus_nm": -2535.583, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 54636.2, "contrast": 0.0635}
  {"defocus_nm": -2535.597, "size": 1024, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 13646.2, "contrast": 0.1068}
  {"defocus_nm": 464.408, "size": 1024, "lens_nm": 3000, "stage_xy_um": [-0.95, -0.81], "mean": 14371.1, "contrast": 0.0945}

Write the first version.

# Budget
Replies left, including this one: 9. Experiments you may still run: 1.