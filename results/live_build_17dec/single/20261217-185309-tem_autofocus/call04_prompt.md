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

# Your experiment e03
```python
import time
import numpy as np
from scipy.ndimage import gaussian_filter
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Experiment: low magnification overview, axes, beam coverage",
         "parameters": {}}

CHARS = "0123456789abcdefghijklmnopqrstuvwxyz"


def thumb(a, n=12):
    s = min(a.shape) // n
    b = a[:n * s, :n * s].reshape(n, s, n, s).mean(axis=(1, 3))
    top = max(float(b.max()), 1e-9)
    q = np.clip(b / top * 35, 0, 35).astype(int)
    return "/".join("".join(CHARS[v] for v in row) for row in q)


def shift_px(a, b):
    """Displacement (row, col) of the content of b relative to a."""
    n = min(a.shape)
    w = np.outer(np.hanning(n), np.hanning(n))

    def prep(u):
        u = gaussian_filter(u[:n, :n], 1.5)
        u = u / max(float(u.mean()), 1e-9)
        u = u - gaussian_filter(u, n / 10.0)
        return np.fft.fft2((u - u.mean()) * w)

    c = np.real(np.fft.ifft2(prep(b) * np.conj(prep(a))))
    i, j = np.unravel_index(int(np.argmax(c)), c.shape)
    peak = float((c.max() - c.mean()) / (c.std() + 1e-12))
    i = int(i) - n if i > n // 2 else int(i)
    j = int(j) - n if j > n // 2 else int(j)
    return [i, j, round(peak, 1)]


def run(microscope, **params):
    m = microscope
    t0 = time.time()
    mag = m.optics.magnification
    foc = m.optics.focusing.tem
    mag0 = mag.value
    d0 = float(foc.defocus)
    int0 = float(m.optics.intensity)
    spot0 = int(m.optics.spot_size_index)
    p = m.specimen.stage.position
    x0, y0 = float(p.x), float(p.y)
    vals = list(mag.available_values)
    noms = np.array([float(v.nominal) for v in vals])
    modes = [str(v.objective_lens_mode) for v in vals]
    out = {"mags": " ".join("%g%s" % (n, "L" if "LM" in s.upper() else "")
                            for n, s in zip(noms, modes)),
           "int0": int0, "spot0": spot0, "images": []}
    ref = {"px": None}

    def raw(expo):
        t = time.time()
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, 512, expo)
        a = np.asarray(r.data, dtype=float)
        px = float(r.metadata.binary_result.pixel_size.x) * 1e9
        return a, px, time.time() - t

    def shoot(tag, expo, show=True):
        """Image with exposure and, if needed, spot size adapted to the camera."""
        for _ in range(4):
            a, px, dt = raw(expo)
            hi = float(np.percentile(a, 99))
            if hi > 400000:
                if expo <= 0.00101:
                    s = int(m.optics.spot_size_index)
                    if s >= 9:
                        break
                    m.optics.spot_size_index = min(9, s + 3)
                else:
                    expo = max(0.001, expo * 0.1)
            elif hi < 3000 and expo < 5:
                expo = min(5.0, expo * 30000.0 / max(hi, 10.0))
            else:
                break
        mean = float(a.mean())
        hp = a - gaussian_filter(a, 20)
        rec = {"tag": tag, "t": round(dt, 2), "px": round(px, 3),
               "ex": round(expo, 4), "spot": int(m.optics.spot_size_index),
               "mean": round(mean), "p1": round(float(np.percentile(a, 1))),
               "p99": round(hi),
               "nz": round(float(hp.std()) / np.sqrt(max(mean, 1.0)), 2),
               "lit": round(float((a > 0.2 * hi).mean()), 2),
               "dI": round(float(m.optics.intensity) - int0, 4),
               "df": round((float(foc.defocus) - d0) * 1e9)}
        if show:
            rec["im"] = thumb(a)
        out["images"].append(rec)
        return a, px, expo

    def guess(px):
        return float(np.clip((ref["px"] / px) ** 2, 0.001, 1.0))

    try:
        a, px, _ = shoot("start", 1.0, False)
        ref["px"] = px
        nom0 = 200000.0
        picks = []
        for target in (50000, 20000, 10000, 5000, 3000, 1500, 600):
            i = int(np.argmin(np.abs(np.log(noms / target))))
            if i not in picks:
                picks.append(i)
        done = {}
        for i in picks:
            if time.time() - t0 > 24:
                break
            m.optics.spot_size_index = spot0
            mag.value = vals[i]
            a, px, ex = shoot("m%g" % noms[i], guess(px * nom0 / noms[i])
                              if i == picks[0] else guess(px * last / noms[i]))
            last = float(noms[i])
            done[i] = (px, ex)

        # image axes against stage axes at two low magnifications
        out["moves"] = []
        for target in (5000, 1500):
            if time.time() - t0 > 38 or not done:
                break
            i = min(done, key=lambda k: abs(np.log(noms[k] / target)))
            px, ex = done[i]
            m.optics.spot_size_index = spot0
            mag.value = vals[i]
            step = 0.12 * 512 * px * 1e-9
            base, px, ex = shoot("base%g" % noms[i], ex, False)
            m.specimen.stage.absolute_move(StagePosition(x=x0 + step, y=y0))
            ax, _, ex = shoot("x+", ex, False)
            m.specimen.stage.absolute_move(StagePosition(x=x0 + step, y=y0 + step))
            ay, _, ex = shoot("y+", ex, False)
            m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
            out["moves"].append({"mag": float(noms[i]), "step_px": round(0.12 * 512, 1),
                                 "x_rc": shift_px(base, ax), "y_rc": shift_px(ax, ay)})

        # beam size against the C2 lens at a low magnification
        if done:
            i = min(done, key=lambda k: abs(np.log(noms[k] / 3000)))
            px, ex = done[i]
            m.optics.spot_size_index = spot0
            mag.value = vals[i]
            for di in (-0.05, 0.05, 0.15):
                if time.time() - t0 > 48:
                    break
                m.optics.intensity = float(np.clip(int0 + di, 0.0, 1.0))
                shoot("int", ex)
    except Exception as exc:
        out["error"] = repr(exc)[:300]
    finally:
        m.optics.intensity = int0
        m.optics.spot_size_index = spot0
        mag.value = mag0
        m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
        foc.defocus = d0
    try:
        shoot("end", 1.0, False)
    except Exception as exc:
        out["end_error"] = repr(exc)[:200]
    out["time_s"] = round(time.time() - t0, 1)
    return out

```

## What it found
An experiment is not scored: ignore pass, FAIL and score. Settings it leaves behind carry over to the second start.
pass rate 0.00, mean time 23.9 s, score 0.000
seed 1: FAIL, 23.5 s, 16 images, check {"defocus_nm": 860.4724540466676}
seed 2: FAIL, 24.2 s, 16 images, check {"defocus_nm": -2541.593926934039}

--- seed 1 (FAIL): start {'defocus_nm': 860.4021951925082}
returned: {"mags": "8300 11000 14000 17500 21500 28500 36000 46000 59000 74000 94000 120000 150000 190000 245000 320000 410000 530000 660000 830000 1.05e+06 1.35e+06 1.7e+06 2.1e+06 2.7e+06 2.95e+06 2.3e+06 1.8e+06 1.45e+06 1.15e+06 870000 690000 540000 420000 340000 275000 215000 160000 125000 98000 77000 62000 50000 20000 15000 7300", "int0": 0.457138, "spot0": 3, "images": [{"tag": "start", "t": 1.97, "px": 0.609, "ex": 1.0, "spot": 3, "mean": 57893, "p1": 51798, "p99": 64257, "nz": 11.34, "lit": 1.0, "dI": 0.0, "df": 0}, {"tag": "m50000", "t": 1.1, "px": 2.307, "ex": 0.0625, "spot": 3, "mean": 36387, "p1": 0, "p99": 53194, "nz": 41.26, "lit": 0.71, "dI": 0.0, "df": 0, "im": "0002goqma000/00cxyyyyyo10/0dyyyyyyyyl0/4xyyyyyyyyy4/jyyyyyyyyyye/syyyyyyyyyyh/wyyyyyyyyyye/tyyyyyyyyyy5/kyyyyyyyyyo0/5xyyyyyyyv40/0axyyyyzt500/004ksupe1000"}, {"tag": "m20000", "t": 1.38, "px": 5.872, "ex": 0.0111, "spot": 3, "mean": 6482, "p1": 0, "p99": 60709, "nz": 69.87, "lit": 0.11, "dI": 0.0, "df": 0, "im": "000000000000/000000000000/000000000000/000003500000/0000gyyn0000/0004yzyy5000/0008yyyy4000/0001tyyj0000/00001b700000/000000000000/000000000000/000000000000"}, {"tag": "m11000", "t": 1.1, "px": 10.819, "ex": 0.0033, "spot": 3, "mean": 1894, "p1": 0, "p99": 59574, "nz": 95.81, "lit": 0.03, "dI": 0.0, "df": 0, "im": "000000000000/000000000000/000000000000/000000000000/000001200000/00001vy40000/00004zy40000/000007500000/000000000000/000000000000/000000000000/000000000000"}, {"tag": "m7300", "t": 1.27, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 54014, "nz": 114.48, "lit": 0.02, "dI": 0.0, "df": 0, "im": "000000000000/000000000000/000000000000/000000000000/000000000000/00000mu00000/00000xz00000/000000000000/000000000000/000000000000/000000000000/000000000000"}, {"tag": "base7300", "t": 0.97, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 54002, "nz": 114.48, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "x+", "t": 0.97, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 53978, "nz": 114.45, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "y+", "t": 1.01, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 54002, "nz": 114.49, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "base7300", "t": 1.18, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 814, "p1": 0, "p99": 53985, "nz": 114.45, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "x+", "t": 1.23, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 53995, "nz": 114.5, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "y+", "t": 1.03, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 54027, "nz": 114.53, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "int", "t": 1.32, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 813, "p1": 0, "p99": 5117, "nz": 17.98, "lit": 0.17, "dI": -0.05, "df": 0, "im": "000000000000/000000000000/000000000000/00008npd0000/0007yyyye000/000myyyzs000/000oyyyyr000/000cyyyyd000/0000essd0000/000000000000/000000000000/000000000000"}, {"tag": "int", "t": 1.47, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 814, "p1": 0, "p99": 30110, "nz": 71.3, "lit": 0.03, "dI": 0.05, "df": 0, "im": "000000000000/000000000000/000000000000/000000000000/000000000000/00000ts10000/00001wz30000/000003500000/000000000000/000000000000/000000000000/000000000000"}, {"tag": "int", "t": 1.01, "px": 15.838, "ex": 0.0248, "spot": 3, "mean": 14415, "p1": 0, "p99": 27348, "nz": 31.04, "lit": 0.55, "dI": 0.15, "df": 0, "im": "000000000000/0008mtsl6000/00hyyyyyye00/0byyyyyyyy80/0ryyyyyyyyq0/1yyyyyyyyyy1/1yyyyyyyyyy2/0uyyyyyyyzw0/0gyyyyyyyyj0/00qyyyyyyt20/001jxyyym200/000017820000"}, {"tag": "end", "t": 0.97, "px": 0.609, "ex": 1.0, "spot": 3, "mean": 57850, "p1": 52301, "p99": 63573, "nz": 10.18, "lit": 1.0, "dI": 0.0, "df": 0}], "moves": [{"mag": 7300.0, "step_px": 61.4, "x_rc": [0, 0, 13.2], "y_rc": [0, 0, 13.2]}, {"mag": 7300.0, "step_px": 61.4, "x_rc": [0, 0, 13.2], "y_rc": [0, 0, 13.2]}], "time_s": 24.5}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 860.404, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 57893.0, "contrast": 0.0471}
  {"defocus_nm": 860.412, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 36387.4, "contrast": 0.6459}
  {"defocus_nm": 860.429, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 6482.4, "contrast": 2.8404}
  {"defocus_nm": 860.41, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 1894.4, "contrast": 5.4038}
  {"defocus_nm": 860.413, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 815.1, "contrast": 7.8973}
  {"defocus_nm": 860.416, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 814.8, "contrast": 7.898}
  {"defocus_nm": 860.426, "size": 512, "lens_nm": 0, "stage_xy_um": [1.02, 1.8], "mean": 814.5, "contrast": 7.8969}
  {"defocus_nm": 860.42, "size": 512, "lens_nm": 0, "stage_xy_um": [1.02, 2.77], "mean": 814.7, "contrast": 7.8972}
  {"defocus_nm": 860.427, "size": 512, "lens_nm": 0, "stage_xy_um": [0.06, 1.81], "mean": 814.4, "contrast": 7.8974}
  {"defocus_nm": 860.435, "size": 512, "lens_nm": 0, "stage_xy_um": [1.01, 1.8], "mean": 814.6, "contrast": 7.8973}
  {"defocus_nm": 860.432, "size": 512, "lens_nm": 0, "stage_xy_um": [1.02, 2.76], "mean": 815.0, "contrast": 7.897}
  {"defocus_nm": 860.444, "size": 512, "lens_nm": 0, "stage_xy_um": [0.06, 1.81], "mean": 813.3, "contrast": 2.208}
  {"defocus_nm": 860.437, "size": 512, "lens_nm": 0, "stage_xy_um": [0.06, 1.81], "mean": 814.1, "contrast": 5.8643}
  {"defocus_nm": 860.451, "size": 512, "lens_nm": 0, "stage_xy_um": [0.06, 1.81], "mean": 812.0, "contrast": 0.9091}
  {"defocus_nm": 860.465, "size": 512, "lens_nm": 0, "stage_xy_um": [0.06, 1.81], "mean": 14415.2, "contrast": 0.9087}
  {"defocus_nm": 860.471, "size": 512, "lens_nm": 0, "stage_xy_um": [0.05, 1.8], "mean": 57850.1, "contrast": 0.0423}

--- seed 2 (FAIL): start {'defocus_nm': -2541.568773219967}
returned: {"mags": "8300 11000 14000 17500 21500 28500 36000 46000 59000 74000 94000 120000 150000 190000 245000 320000 410000 530000 660000 830000 1.05e+06 1.35e+06 1.7e+06 2.1e+06 2.7e+06 2.95e+06 2.3e+06 1.8e+06 1.45e+06 1.15e+06 870000 690000 540000 420000 340000 275000 215000 160000 125000 98000 77000 62000 50000 20000 15000 7300", "int0": 0.457138, "spot0": 3, "images": [{"tag": "start", "t": 0.79, "px": 0.609, "ex": 1.0, "spot": 3, "mean": 54657, "p1": 46754, "p99": 63212, "nz": 16.43, "lit": 1.0, "dI": 0.0, "df": 0}, {"tag": "m50000", "t": 1.17, "px": 2.307, "ex": 0.0625, "spot": 3, "mean": 35952, "p1": 0, "p99": 50414, "nz": 37.38, "lit": 0.74, "dI": 0.0, "df": 0, "im": "0002djib1000/00bwyyyyva00/09yyyyyyyyc0/0uyyyyyyyyx4/8yyyyyyyyyyj/fyyyyyyyyyzu/fyyyyyyyyyyy/byyyyyyyyyyy/2xyyyyyyyyyt/0iyyyyyyyyyg/01ryyyyyyyt1/002nyyyyyr30"}, {"tag": "m20000", "t": 1.08, "px": 5.872, "ex": 0.0111, "spot": 3, "mean": 6482, "p1": 0, "p99": 57366, "nz": 66.89, "lit": 0.12, "dI": 0.0, "df": 0, "im": "000000000000/000000000000/000000000000/000002200000/0000eyyi0000/0001xyyy8000/0001yzyye000/0000nyyy5000/00001gm90000/000000000000/000000000000/000000000000"}, {"tag": "m11000", "t": 1.13, "px": 10.819, "ex": 0.0033, "spot": 3, "mean": 1894, "p1": 0, "p99": 56258, "nz": 91.61, "lit": 0.04, "dI": 0.0, "df": 0, "im": "000000000000/000000000000/000000000000/000000000000/000001100000/00000uw40000/00001xza0000/000008e00000/000000000000/000000000000/000000000000/000000000000"}, {"tag": "m7300", "t": 1.65, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51088, "nz": 109.31, "lit": 0.02, "dI": 0.0, "df": 0, "im": "000000000000/000000000000/000000000000/000000000000/000000000000/00000fl00000/00000nz00000/000000000000/000000000000/000000000000/000000000000/000000000000"}, {"tag": "base7300", "t": 1.21, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51075, "nz": 109.31, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "x+", "t": 1.86, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51100, "nz": 109.32, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "y+", "t": 1.6, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51074, "nz": 109.32, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "base7300", "t": 1.35, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51077, "nz": 109.3, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "x+", "t": 1.34, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51075, "nz": 109.32, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "y+", "t": 1.19, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 815, "p1": 0, "p99": 51047, "nz": 109.29, "lit": 0.02, "dI": 0.0, "df": 0}, {"tag": "int", "t": 1.44, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 813, "p1": 0, "p99": 5033, "nz": 17.72, "lit": 0.17, "dI": -0.05, "df": 0, "im": "000000000000/000000000000/000000000000/00007mna0000/0006xyyyd000/000kyzyyt000/000lyyyyw000/0009yyyyl000/0000dvxm2000/000000000000/000000000000/000000000000"}, {"tag": "int", "t": 1.5, "px": 15.838, "ex": 0.0014, "spot": 3, "mean": 814, "p1": 0, "p99": 31437, "nz": 73.79, "lit": 0.03, "dI": 0.05, "df": 0, "im": "000000000000/000000000000/000000000000/000000000000/000000000000/00000nt20000/00000xz40000/000004400000/000000000000/000000000000/000000000000/000000000000"}, {"tag": "int", "t": 1.08, "px": 15.838, "ex": 0.0245, "spot": 3, "mean": 14279, "p1": 0, "p99": 27356, "nz": 31.11, "lit": 0.54, "dI": 0.15, "df": 0, "im": "000000000000/0005jrsl7000/00cxyyyyyh00/07yyyyyyyyb0/0oyyyyyyyys0/0xyyyyyyyzy2/1yyyyyyyyyy2/0uyyyyyyyyv0/0gyyyyyyyyh0/01qyyyyyyq10/001jxyywi100/000016600000"}, {"tag": "end", "t": 1.07, "px": 0.609, "ex": 1.0, "spot": 3, "mean": 54629, "p1": 48324, "p99": 61321, "nz": 13.02, "lit": 1.0, "dI": 0.0, "df": 0}], "moves": [{"mag": 7300.0, "step_px": 61.4, "x_rc": [0, 0, 13.0], "y_rc": [0, 0, 13.0]}, {"mag": 7300.0, "step_px": 61.4, "x_rc": [0, 0, 13.0], "y_rc": [0, 0, 13.0]}], "time_s": 25.5}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": -2541.563, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 54657.3, "contrast": 0.0703}
  {"defocus_nm": -2541.546, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 35951.8, "contrast": 0.5959}
  {"defocus_nm": -2541.537, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 6481.8, "contrast": 2.75}
  {"defocus_nm": -2541.552, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 1894.3, "contrast": 5.2471}
  {"defocus_nm": -2541.566, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 815.0, "contrast": 7.6751}
  {"defocus_nm": -2541.562, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 815.1, "contrast": 7.6747}
  {"defocus_nm": -2541.562, "size": 512, "lens_nm": 0, "stage_xy_um": [0.02, -0.81], "mean": 815.1, "contrast": 7.675}
  {"defocus_nm": -2541.552, "size": 512, "lens_nm": 0, "stage_xy_um": [0.02, 0.17], "mean": 815.0, "contrast": 7.6745}
  {"defocus_nm": -2541.551, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.79], "mean": 815.0, "contrast": 7.6747}
  {"defocus_nm": -2541.538, "size": 512, "lens_nm": 0, "stage_xy_um": [0.01, -0.81], "mean": 815.1, "contrast": 7.6747}
  {"defocus_nm": -2541.538, "size": 512, "lens_nm": 0, "stage_xy_um": [0.02, 0.16], "mean": 814.9, "contrast": 7.6747}
  {"defocus_nm": -2541.561, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 813.2, "contrast": 2.1852}
  {"defocus_nm": -2541.569, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 814.2, "contrast": 5.9953}
  {"defocus_nm": -2541.569, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 812.1, "contrast": 0.9187}
  {"defocus_nm": -2541.587, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.94, -0.8], "mean": 14278.6, "contrast": 0.9184}
  {"defocus_nm": -2541.593, "size": 512, "lens_nm": 0, "stage_xy_um": [-0.95, -0.81], "mean": 54629.4, "contrast": 0.0557}

# Your latest version (v02)
```python
import time
import numpy as np
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition

SKILL = {"name": "tem_autofocus", "task": "tem_autofocus", "instrument": "TEM",
         "description": "Signed defocus from a joint Thon ring fit at known lens steps, "
                        "checked symmetrically on both sides of focus",
         "parameters": {}}

NB = 256                                  # bins, linear in k^2
GRID = np.arange(300.0, 9000.0, 10.0)     # |defocus| in nm
TIME_BUDGET_S = 45.0


def wavelength_nm(volts):
    return 1.226426 / np.sqrt(volts * (1.0 + 0.978476e-6 * volts))


def ring_profile(img, px_nm):
    a = np.asarray(img, dtype=float)
    n = min(a.shape)
    a = a[:n, :n]
    w = np.hanning(n)
    a = (a - a.mean()) * np.outer(w, w)
    p = np.abs(np.fft.fft2(a)) ** 2
    f = np.fft.fftfreq(n, px_nm)
    k2 = f[:, None] ** 2 + f[None, :] ** 2
    kmax2 = (0.5 / px_nm) ** 2
    idx = (k2 / kmax2 * NB).astype(int)
    ok = idx < NB
    s = np.bincount(idx[ok], weights=p[ok], minlength=NB)
    c = np.bincount(idx[ok], minlength=NB)
    return (np.arange(NB) + 0.5) / NB * kmax2, s / np.maximum(c, 1)


class Fitter:
    """Correlation of a detrended log power profile with ring patterns."""

    def __init__(self, lam):
        self.lam = lam
        self.cache = {}
        self.first = NB // 25

    def templates(self, k2, px_nm):
        key = round(px_nm, 5)
        if key not in self.cache:
            t = -np.cos(2 * np.pi * self.lam * GRID[:, None] * k2[None, :])
            t = t - gaussian_filter1d(t, NB / 12.0, axis=1)
            t = t[:, self.first:]
            t = t - t.mean(axis=1, keepdims=True)
            t = t / np.sqrt((t * t).sum(axis=1, keepdims=True) + 1e-12)
            self.cache[key] = t
        return self.cache[key]

    def curve(self, img, px_nm):
        k2, p = ring_profile(img, px_nm)
        y = np.log(p + 1e-9)
        y = y - gaussian_filter1d(y, NB / 12.0)
        y = y[self.first:]
        y = y - y.mean()
        y = y / np.sqrt((y * y).sum() + 1e-12)
        return self.templates(k2, px_nm) @ y


def is_empty(img):
    """True when the view holds little more than shot noise."""
    a = np.asarray(img, dtype=float)
    mean = float(a.mean())
    if mean < 20:
        return True
    n = min(a.shape)
    r = a - gaussian_filter(a, n / 25.0)
    return float(r.std()) / mean < 2.0 / np.sqrt(mean)


def joint_fit(curves, offsets_nm):
    """One signed defocus (at offset 0) that explains all images."""
    d = np.arange(-6000.0, 6001.0, 10.0)
    total = np.zeros_like(d)
    for c, off in zip(curves, offsets_nm):
        total += np.interp(np.abs(d + off), GRID, c, left=0.0, right=0.0)
    i = int(np.argmax(total))
    far = np.abs(d - d[i]) > 400
    return float(d[i]), float(total[i]), float(total[far].max())


def run(microscope, **params):
    m = microscope
    foc = m.optics.focusing.tem
    t0 = time.time()
    start_lens = float(foc.defocus)
    p0 = m.specimen.stage.position
    x0, y0 = float(p0.x), float(p0.y)
    fitter = Fitter(wavelength_nm(float(m.optics.acceleration_voltage.value)))
    log = []
    state = {"images": 0, "expo": 1.0, "moved": False}

    def left():
        return TIME_BUDGET_S - (time.time() - t0)

    def shoot(lens, size):
        foc.defocus = lens
        r = m.acquisition.acquire_camera_image(CameraType.BM_CETA, size, state["expo"])
        state["images"] += 1
        a = np.asarray(r.data, dtype=float)
        return a, float(r.metadata.binary_result.pixel_size.x) * 1e9

    def check(lens, size):
        """Image both sides of the supposed focus; return error in nm or None."""
        step = 1500.0
        mags, scores = [], []
        for sign in (1.0, -1.0):
            a, px = shoot(lens + sign * step * 1e-9, size)
            c = fitter.curve(a, px)
            near = np.abs(GRID - step) <= 700
            cc = np.where(near, c, -9.0)
            i = int(np.argmax(cc))
            mags.append(float(GRID[i]))
            scores.append(float(cc[i]))
        err = 0.5 * (mags[0] - mags[1])
        half_sum = 0.5 * (mags[0] + mags[1])
        ok = min(scores) > 0.5 and abs(half_sum - step) < 100
        log.append({"check_nm": mags, "scores": [round(s, 3) for s in scores],
                    "error_nm": err, "ok": ok})
        return err if ok else None

    def focus_here(size, first=None):
        """Return the verified lens value, or None."""
        offs = [0.0, 2000.0, -2000.0]
        curves = []
        for off in offs:
            if off == 0.0 and first is not None:
                a, px = first
            else:
                a, px = shoot(start_lens + off * 1e-9, size)
            curves.append(fitter.curve(a, px))
        d, best, second = joint_fit(curves, offs)
        log.append({"size": size, "defocus_nm": d, "score": round(best, 3),
                    "second": round(second, 3)})
        if best < 0.8 or best - second < 0.15:
            return None
        lens = start_lens - d * 1e-9
        for _ in range(3):
            if left() < 5:
                return None
            err = check(lens, size)
            if err is None:
                return None
            lens -= err * 1e-9
            if abs(err) < 150:
                return lens
        return None

    # start view first, then rings of growing radius around it
    places = [(0.0, 0.0)]
    for radius, count in ((0.4, 4), (0.9, 6), (1.6, 8), (2.6, 8)):
        for j in range(count):
            ang = 2 * np.pi * j / count
            places.append((radius * np.cos(ang), radius * np.sin(ang)))

    result = None
    error = None
    try:
        for dx, dy in places:
            if left() < 8:
                break
            if dx != 0.0 or dy != 0.0:
                m.specimen.stage.absolute_move(
                    StagePosition(x=x0 + dx * 1e-6, y=y0 + dy * 1e-6))
                state["moved"] = True
            first = shoot(start_lens, 512)
            mean = float(first[0].mean())
            if mean < 5000 and state["expo"] < 8:
                state["expo"] = float(min(8.0, state["expo"] * 40000.0 / max(mean, 1.0)))
                first = shoot(start_lens, 512)
            elif first[0].max() >= 0.98 * 8000 * 64:
                state["expo"] = state["expo"] * 0.1
                first = shoot(start_lens, 512)
            if is_empty(first[0]):
                log.append({"place_um": [round(dx, 2), round(dy, 2)], "empty": True})
                continue
            result = focus_here(512, first)
            if result is None and left() > 18:
                result = focus_here(1024)
            if result is not None:
                break
    except Exception as exc:
        error = repr(exc)
        result = None

    if result is not None:
        foc.defocus = result
    else:
        foc.defocus = start_lens
        if state["moved"]:
            try:
                m.specimen.stage.absolute_move(StagePosition(x=x0, y=y0))
            except Exception as exc:
                error = (error or "") + " restore: " + repr(exc)

    out = {"verified": result is not None,
           "lens_change_nm": (float(foc.defocus) - start_lens) * 1e9,
           "images": state["images"], "stage_moved": state["moved"],
           "time_s": round(time.time() - t0, 2), "log": log}
    if error:
        out["error"] = error
    return out

```

# Evidence
All official seeds pass (score 0.989). ## Stress cases: starts harder than the official seeds (each case names what was changed)
pass rate 0.56, mean time 27.1 s, score 0.510
seed 1 on hole: pass, 35.2 s, 53 images, check {"defocus_nm": -5.982030345736229}
seed 2 on hole: pass, 33.6 s, 44 images, check {"defocus_nm": -0.11665524253278142}
seed 3 on hole: pass, 19.7 s, 23 images, check {"defocus_nm": 14.49191134322188}
seed 1 on MgO_cubes_on_lacey: FAIL, 13.4 s, 11 images, check {"defocus_nm": -59.627927528430185}
seed 2 on MgO_cubes_on_lacey: pass, 13.6 s, 8 images, check {"defocus_nm": -5.624299269460413}
seed 3 on MgO_cubes_on_lacey: pass, 28.4 s, 22 images, check {"defocus_nm": -0.7548001821545762}
seed 1 on SrTiO3_ion_milled: FAIL, 32.6 s, 39 images, check {"defocus_nm": 860.5139211085091}
seed 2 on SrTiO3_ion_milled: FAIL, 33.9 s, 39 images, check {"defocus_nm": -2535.5240181114527}
seed 3 on SrTiO3_ion_milled: FAIL, 33.7 s, 42 images, check {"defocus_nm": 2503.180640410223}

--- seed 1 on MgO_cubes_on_lacey (FAIL): start {'defocus_nm': 854.4027741475484}
returned: {"verified": true, "lens_change_nm": -920.0000000000001, "images": 11, "stage_moved": true, "time_s": 14.62, "log": [{"size": 512, "defocus_nm": -1950.0, "score": 0.217, "second": 0.199}, {"size": 1024, "defocus_nm": 4580.0, "score": 0.367, "second": 0.363}, {"size": 512, "defocus_nm": 920.0, "score": 1.69, "second": 0.77}, {"check_nm": [1510.0, 1510.0], "scores": [0.644, 0.64], "error_nm": 0.0, "ok": true}]}
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 854.399, "size": 512, "lens_nm": -488, "stage_xy_um": [0.05, 1.8], "mean": 57972.6, "contrast": 0.0108}
  {"defocus_nm": 2860.395, "size": 512, "lens_nm": 1512, "stage_xy_um": [0.05, 1.8], "mean": 60013.0, "contrast": 0.0129}
  {"defocus_nm": -1145.593, "size": 512, "lens_nm": -2488, "stage_xy_um": [0.05, 1.8], "mean": 56020.6, "contrast": 0.012}
  {"defocus_nm": 860.4, "size": 1024, "lens_nm": -488, "stage_xy_um": [0.05, 1.8], "mean": 14493.3, "contrast": 0.02}
  {"defocus_nm": 2860.403, "size": 1024, "lens_nm": 1512, "stage_xy_um": [0.05, 1.8], "mean": 15004.1, "contrast": 0.0213}
  {"defocus_nm": -1145.591, "size": 1024, "lens_nm": -2488, "stage_xy_um": [0.05, 1.8], "mean": 14002.9, "contrast": 0.021}
  {"defocus_nm": 860.405, "size": 512, "lens_nm": -488, "stage_xy_um": [0.45, 1.8], "mean": 57766.9, "contrast": 0.0814}
  {"defocus_nm": 2860.404, "size": 512, "lens_nm": 1512, "stage_xy_um": [0.45, 1.8], "mean": 59908.8, "contrast": 0.1665}
  {"defocus_nm": -1145.605, "size": 512, "lens_nm": -2488, "stage_xy_um": [0.45, 1.8], "mean": 55713.9, "contrast": 0.112}
  {"defocus_nm": 1440.396, "size": 512, "lens_nm": 92, "stage_xy_um": [0.45, 1.8], "mean": 58271.4, "contrast": 0.1166}
  {"defocus_nm": -1565.621, "size": 512, "lens_nm": -2908, "stage_xy_um": [0.45, 1.8], "mean": 55357.4, "contrast": 0.1328}

--- seed 1 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': 854.401452033016}
returned: {"verified": false, "lens_change_nm": 0.0, "images": 39, "stage_moved": true, "time_s": 37.37, "log": [{"size": 512, "defocus_nm": 580.0, "score": 0.249, "second": 0.202}, {"size": 1024, "defocus_nm": 3350.0, "score": 0.331, "second": 0.271}, {"size": 512, "defocus_nm": 5200.0, "score": 0.444, "second": 0.38}, {"size": 1024, "defocus_nm": -3840.0, "score": 0.385, "second": 0.314}, {"size": 512, "defocus_nm": -3980.0, "score": 0.251, "second": 0.208}, {"size": 1024, "defocus_nm": -1610.0, "score": 0.307, "second": 0.298}, {"size": 512, "defocus_nm": -4600.0, "score": 0.285, "second": 0.222}, {"size": 1024, "defocus_nm": -3950.0, "score": 0.357, "second": 0.353}, {"size": 512, "defocus_nm": 46
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 854.402, "size": 512, "lens_nm": -488, "stage_xy_um": [0.04, 1.8], "mean": 57973.3, "contrast": 0.0099}
  {"defocus_nm": 2860.406, "size": 512, "lens_nm": 1512, "stage_xy_um": [0.04, 1.8], "mean": 60026.2, "contrast": 0.0097}
  {"defocus_nm": -1145.598, "size": 512, "lens_nm": -2488, "stage_xy_um": [0.04, 1.8], "mean": 56015.4, "contrast": 0.0101}
  {"defocus_nm": 860.407, "size": 1024, "lens_nm": -488, "stage_xy_um": [0.04, 1.8], "mean": 14492.4, "contrast": 0.0193}
  {"defocus_nm": 2860.388, "size": 1024, "lens_nm": 1512, "stage_xy_um": [0.04, 1.8], "mean": 15006.8, "contrast": 0.019}
  {"defocus_nm": -1145.619, "size": 1024, "lens_nm": -2488, "stage_xy_um": [0.04, 1.8], "mean": 14008.3, "contrast": 0.0196}
  {"defocus_nm": 860.402, "size": 512, "lens_nm": -488, "stage_xy_um": [0.44, 1.8], "mean": 57993.2, "contrast": 0.0099}
  {"defocus_nm": 2860.399, "size": 512, "lens_nm": 1512, "stage_xy_um": [0.44, 1.8], "mean": 60047.0, "contrast": 0.0097}
  {"defocus_nm": -1145.586, "size": 512, "lens_nm": -2488, "stage_xy_um": [0.44, 1.8], "mean": 56036.3, "contrast": 0.0101}
  {"defocus_nm": 860.413, "size": 1024, "lens_nm": -488, "stage_xy_um": [0.44, 1.8], "mean": 14498.1, "contrast": 0.0192}
  {"defocus_nm": 2860.408, "size": 1024, "lens_nm": 1512, "stage_xy_um": [0.44, 1.8], "mean": 15013.3, "contrast": 0.0189}
  {"defocus_nm": -1145.588, "size": 1024, "lens_nm": -2488, "stage_xy_um": [0.44, 1.8], "mean": 14011.5, "contrast": 0.0196}
  {"defocus_nm": 860.425, "size": 512, "lens_nm": -488, "stage_xy_um": [0.06, 2.2], "mean": 57993.1, "contrast": 0.0099}
  {"defocus_nm": 2860.423, "size": 512, "lens_nm": 1512, "stage_xy_um": [0.06, 2.2], "mean": 60045.3, "contrast": 0.0097}
  {"defocus_nm": -1145.578, "size": 512, "lens_nm": -2488, "stage_xy_um": [0.06, 2.2], "mean": 56033.9, "contrast": 0.0101}
  {"defocus_nm": 860.421, "size": 1024, "lens_nm": -488, "stage_xy_um": [0.06, 2.2], "mean": 14497.7, "contrast": 0.0193}
  {"defocus_nm": 2860.431, "size": 1024, "lens_nm": 1512, "stage_xy_um": [0.06, 2.2], "mean": 15010.7, "contrast": 0.019}
  {"defocus_nm": -1145.591, "size": 1024, "lens_nm": -2488, "stage_xy_um": [0.06, 2.2], "mean": 14008.2, "contrast": 0.0196}
  {"defocus_nm": 860.405, "size": 512, "lens_nm": -488, "stage_xy_um": [-0.36, 1.82], "mean": 57988.1, "contrast": 0.0099}
  {"defocus_nm": 2860.412, "size": 512, "lens_nm": 1512, "stage_xy_um": [-0.36, 1.82], "mean": 60040.2, "contrast": 0.0098}
  {"defocus_nm": -1145.588, "size": 512, "lens_nm": -2488, "stage_xy_um": [-0.36, 1.82], "mean": 56035.8, "contrast": 0.0101}
  {"defocus_nm": 860.392, "size": 1024, "lens_nm": -488, "stage_xy_um": [-0.36, 1.82], "mean": 14498.8, "contrast": 0.0193}
  {"defocus_nm": 2860.392, "size": 1024, "lens_nm": 1512, "stage_xy_um": [-0.36, 1.82], "mean": 15013.6, "contrast": 0.0189}
  {"defocus_nm": -1145.591, "size": 1024, "lens_nm": -2488, "stage_xy_um": [-0.36, 1.82], "mean": 14012.5, "contrast": 0.0196}
  {"defocus_nm": 860.406, "size": 512, "lens_nm": -488, "stage_xy_um": [0.03, 1.4], "mean": 58008.6, "contrast": 0.0099}
  {"defocus_nm": 2860.404, "size": 512, "lens_nm": 1512, "stage_xy_um": [0.03, 1.4], "mean": 60062.8, "contrast": 0.0098}
  {"defocus_nm": -1145.592, "size": 512, "lens_nm": -2488, "stage_xy_um": [0.03, 1.4], "mean": 56055.7, "contrast": 0.0101}
  {"defocus_nm": 860.428, "size": 1024, "lens_nm": -488, "stage_xy_um": [0.03, 1.4], "mean": 14503.0, "contrast": 0.0193}
  {"defocus_nm": 2860.451, "size": 1024, "lens_nm": 1512, "stage_xy_um": [0.03, 1.4], "mean": 15015.1, "contrast": 0.0189}
  {"defocus_nm": -1145.541, "size": 1024, "lens_nm": -2488, "stage_xy_um": [0.03, 1.4], "mean": 14013.9, "contrast": 0.0196}

--- seed 2 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': -2541.5684398735616}
returned: {"verified": false, "lens_change_nm": 0.0, "images": 39, "stage_moved": true, "time_s": 38.46, "log": [{"size": 512, "defocus_nm": 3700.0, "score": 0.329, "second": 0.186}, {"size": 1024, "defocus_nm": 3620.0, "score": 0.389, "second": 0.336}, {"size": 512, "defocus_nm": 5440.0, "score": 0.336, "second": 0.228}, {"size": 1024, "defocus_nm": 4430.0, "score": 0.315, "second": 0.313}, {"size": 512, "defocus_nm": -5600.0, "score": 0.202, "second": 0.201}, {"size": 1024, "defocus_nm": -3330.0, "score": 0.436, "second": 0.372}, {"size": 512, "defocus_nm": -4990.0, "score": 0.402, "second": 0.254}, {"size": 1024, "defocus_nm": -1170.0, "score": 0.338, "second": 0.272}, {"size": 512, "defocus_nm": -
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": -2541.561, "size": 512, "lens_nm": -1986, "stage_xy_um": [-0.94, -0.81], "mean": 54725.3, "contrast": 0.0102}
  {"defocus_nm": -535.56, "size": 512, "lens_nm": 14, "stage_xy_um": [-0.94, -0.81], "mean": 56618.0, "contrast": 0.0101}
  {"defocus_nm": -4541.569, "size": 512, "lens_nm": -3986, "stage_xy_um": [-0.94, -0.81], "mean": 52940.5, "contrast": 0.0104}
  {"defocus_nm": -2535.584, "size": 1024, "lens_nm": -1986, "stage_xy_um": [-0.94, -0.81], "mean": 13683.4, "contrast": 0.0198}
  {"defocus_nm": -535.58, "size": 1024, "lens_nm": 14, "stage_xy_um": [-0.94, -0.81], "mean": 14154.5, "contrast": 0.0195}
  {"defocus_nm": -4541.57, "size": 1024, "lens_nm": -3986, "stage_xy_um": [-0.94, -0.81], "mean": 13236.1, "contrast": 0.0201}
  {"defocus_nm": -2535.58, "size": 512, "lens_nm": -1986, "stage_xy_um": [-0.54, -0.81], "mean": 54745.3, "contrast": 0.0102}
  {"defocus_nm": -535.58, "size": 512, "lens_nm": 14, "stage_xy_um": [-0.54, -0.81], "mean": 56626.1, "contrast": 0.01}
  {"defocus_nm": -4541.565, "size": 512, "lens_nm": -3986, "stage_xy_um": [-0.54, -0.81], "mean": 52951.2, "contrast": 0.0104}
  {"defocus_nm": -2535.563, "size": 1024, "lens_nm": -1986, "stage_xy_um": [-0.54, -0.81], "mean": 13685.2, "contrast": 0.0198}
  {"defocus_nm": -535.563, "size": 1024, "lens_nm": 14, "stage_xy_um": [-0.54, -0.81], "mean": 14153.1, "contrast": 0.0195}
  {"defocus_nm": -4541.564, "size": 1024, "lens_nm": -3986, "stage_xy_um": [-0.54, -0.81], "mean": 13234.8, "contrast": 0.0202}
  {"defocus_nm": -2535.565, "size": 512, "lens_nm": -1986, "stage_xy_um": [-0.93, -0.41], "mean": 54734.1, "contrast": 0.0102}
  {"defocus_nm": -535.555, "size": 512, "lens_nm": 14, "stage_xy_um": [-0.93, -0.41], "mean": 56619.4, "contrast": 0.0101}
  {"defocus_nm": -4541.558, "size": 512, "lens_nm": -3986, "stage_xy_um": [-0.93, -0.41], "mean": 52947.1, "contrast": 0.0104}
  {"defocus_nm": -2535.547, "size": 1024, "lens_nm": -1986, "stage_xy_um": [-0.93, -0.41], "mean": 13684.4, "contrast": 0.0198}
  {"defocus_nm": -535.549, "size": 1024, "lens_nm": 14, "stage_xy_um": [-0.93, -0.41], "mean": 14155.1, "contrast": 0.0195}
  {"defocus_nm": -4541.551, "size": 1024, "lens_nm": -3986, "stage_xy_um": [-0.93, -0.41], "mean": 13237.3, "contrast": 0.0202}
  {"defocus_nm": -2535.545, "size": 512, "lens_nm": -1986, "stage_xy_um": [-1.34, -0.8], "mean": 54742.2, "contrast": 0.0102}
  {"defocus_nm": -535.541, "size": 512, "lens_nm": 14, "stage_xy_um": [-1.34, -0.8], "mean": 56623.5, "contrast": 0.01}
  {"defocus_nm": -4541.538, "size": 512, "lens_nm": -3986, "stage_xy_um": [-1.34, -0.8], "mean": 52951.9, "contrast": 0.0104}
  {"defocus_nm": -2535.535, "size": 1024, "lens_nm": -1986, "stage_xy_um": [-1.34, -0.8], "mean": 13688.1, "contrast": 0.0199}
  {"defocus_nm": -535.532, "size": 1024, "lens_nm": 14, "stage_xy_um": [-1.34, -0.8], "mean": 14156.2, "contrast": 0.0195}
  {"defocus_nm": -4541.525, "size": 1024, "lens_nm": -3986, "stage_xy_um": [-1.34, -0.8], "mean": 13237.2, "contrast": 0.0202}
  {"defocus_nm": -2535.532, "size": 512, "lens_nm": -1986, "stage_xy_um": [-0.96, -1.21], "mean": 54740.4, "contrast": 0.0102}
  {"defocus_nm": -535.53, "size": 512, "lens_nm": 14, "stage_xy_um": [-0.96, -1.21], "mean": 56623.6, "contrast": 0.0101}
  {"defocus_nm": -4541.539, "size": 512, "lens_nm": -3986, "stage_xy_um": [-0.96, -1.21], "mean": 52949.9, "contrast": 0.0104}
  {"defocus_nm": -2535.543, "size": 512, "lens_nm": -1986, "stage_xy_um": [-0.04, -0.81], "mean": 54744.5, "contrast": 0.0102}
  {"defocus_nm": -535.544, "size": 512, "lens_nm": 14, "stage_xy_um": [-0.04, -0.81], "mean": 56626.8, "contrast": 0.01}
  {"defocus_nm": -4541.553, "size": 512, "lens_nm": -3986, "stage_xy_um": [-0.04, -0.81], "mean": 52952.4, "contrast": 0.0104}

--- seed 3 on SrTiO3_ion_milled (FAIL): start {'defocus_nm': 2503.1885275901764}
returned: {"verified": false, "lens_change_nm": 0.0, "images": 42, "stage_moved": true, "time_s": 38.58, "log": [{"size": 512, "defocus_nm": 5880.0, "score": 0.409, "second": 0.293}, {"size": 1024, "defocus_nm": 4870.0, "score": 0.377, "second": 0.343}, {"size": 512, "defocus_nm": -4380.0, "score": 0.313, "second": 0.206}, {"size": 1024, "defocus_nm": -3710.0, "score": 0.385, "second": 0.368}, {"size": 512, "defocus_nm": -3590.0, "score": 0.326, "second": 0.254}, {"size": 1024, "defocus_nm": 5890.0, "score": 0.439, "second": 0.387}, {"size": 512, "defocus_nm": 2210.0, "score": 0.243, "second": 0.229}, {"size": 1024, "defocus_nm": -2430.0, "score": 0.346, "second": 0.344}, {"size": 512, "defocus_nm": 4
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 2503.187, "size": 512, "lens_nm": 1553, "stage_xy_um": [-1.65, -1.05], "mean": 59657.4, "contrast": 0.0098}
  {"defocus_nm": 4503.191, "size": 512, "lens_nm": 3553, "stage_xy_um": [-1.65, -1.05], "mean": 61803.0, "contrast": 0.0096}
  {"defocus_nm": 497.197, "size": 512, "lens_nm": -447, "stage_xy_um": [-1.65, -1.05], "mean": 57620.7, "contrast": 0.0099}
  {"defocus_nm": 2503.194, "size": 1024, "lens_nm": 1553, "stage_xy_um": [-1.65, -1.05], "mean": 14914.9, "contrast": 0.019}
  {"defocus_nm": 4503.196, "size": 1024, "lens_nm": 3553, "stage_xy_um": [-1.65, -1.05], "mean": 15448.6, "contrast": 0.0187}
  {"defocus_nm": 497.201, "size": 1024, "lens_nm": -447, "stage_xy_um": [-1.65, -1.05], "mean": 14404.8, "contrast": 0.0193}
  {"defocus_nm": 2503.199, "size": 512, "lens_nm": 1553, "stage_xy_um": [-1.25, -1.05], "mean": 59666.7, "contrast": 0.0098}
  {"defocus_nm": 4503.196, "size": 512, "lens_nm": 3553, "stage_xy_um": [-1.25, -1.05], "mean": 61806.7, "contrast": 0.0096}
  {"defocus_nm": 497.201, "size": 512, "lens_nm": -447, "stage_xy_um": [-1.25, -1.05], "mean": 57630.9, "contrast": 0.0099}
  {"defocus_nm": 2503.189, "size": 1024, "lens_nm": 1553, "stage_xy_um": [-1.25, -1.05], "mean": 14917.2, "contrast": 0.019}
  {"defocus_nm": 4503.167, "size": 1024, "lens_nm": 3553, "stage_xy_um": [-1.25, -1.05], "mean": 15452.6, "contrast": 0.0187}
  {"defocus_nm": 497.17, "size": 1024, "lens_nm": -447, "stage_xy_um": [-1.25, -1.05], "mean": 14407.0, "contrast": 0.0193}
  {"defocus_nm": 2503.164, "size": 512, "lens_nm": 1553, "stage_xy_um": [-1.64, -0.65], "mean": 59665.2, "contrast": 0.0098}
  {"defocus_nm": 4503.157, "size": 512, "lens_nm": 3553, "stage_xy_um": [-1.64, -0.65], "mean": 61803.8, "contrast": 0.0096}
  {"defocus_nm": 497.145, "size": 512, "lens_nm": -447, "stage_xy_um": [-1.64, -0.65], "mean": 57623.0, "contrast": 0.0099}
  {"defocus_nm": 2503.139, "size": 1024, "lens_nm": 1553, "stage_xy_um": [-1.64, -0.65], "mean": 14914.7, "contrast": 0.019}
  {"defocus_nm": 4503.138, "size": 1024, "lens_nm": 3553, "stage_xy_um": [-1.64, -0.65], "mean": 15452.2, "contrast": 0.0187}
  {"defocus_nm": 497.149, "size": 1024, "lens_nm": -447, "stage_xy_um": [-1.64, -0.65], "mean": 14407.4, "contrast": 0.0193}
  {"defocus_nm": 2503.141, "size": 512, "lens_nm": 1553, "stage_xy_um": [-2.05, -1.04], "mean": 59662.9, "contrast": 0.0098}
  {"defocus_nm": 4503.14, "size": 512, "lens_nm": 3553, "stage_xy_um": [-2.05, -1.04], "mean": 61800.4, "contrast": 0.0096}
  {"defocus_nm": 497.143, "size": 512, "lens_nm": -447, "stage_xy_um": [-2.05, -1.04], "mean": 57618.4, "contrast": 0.0099}
  {"defocus_nm": 2503.133, "size": 1024, "lens_nm": 1553, "stage_xy_um": [-2.05, -1.04], "mean": 14914.0, "contrast": 0.019}
  {"defocus_nm": 4503.143, "size": 1024, "lens_nm": 3553, "stage_xy_um": [-2.05, -1.04], "mean": 15449.5, "contrast": 0.0187}
  {"defocus_nm": 497.149, "size": 1024, "lens_nm": -447, "stage_xy_um": [-2.05, -1.04], "mean": 14406.8, "contrast": 0.0193}
  {"defocus_nm": 2503.156, "size": 512, "lens_nm": 1553, "stage_xy_um": [-1.66, -1.45], "mean": 59664.3, "contrast": 0.0098}
  {"defocus_nm": 4503.16, "size": 512, "lens_nm": 3553, "stage_xy_um": [-1.66, -1.45], "mean": 61811.3, "contrast": 0.0096}
  {"defocus_nm": 497.165, "size": 512, "lens_nm": -447, "stage_xy_um": [-1.66, -1.45], "mean": 57625.8, "contrast": 0.01}
  {"defocus_nm": 2503.163, "size": 512, "lens_nm": 1553, "stage_xy_um": [-0.75, -1.06], "mean": 59659.9, "contrast": 0.0097}
  {"defocus_nm": 4503.172, "size": 512, "lens_nm": 3553, "stage_xy_um": [-0.75, -1.06], "mean": 61802.5, "contrast": 0.0096}
  {"defocus_nm": 497.175, "size": 512, "lens_nm": -447, "stage_xy_um": [-0.75, -1.06], "mean": 57625.8, "contrast": 0.01}

--- seed 1 on hole (pass): start {'defocus_nm': 1038.040299295954}
returned: {"verified": true, "lens_change_nm": -1050.0, "images": 53, "stage_moved": true, "time_s": 40.22, "log": [{"size": 512, "defocus_nm": 5200.0, "score": 0.399, "second": 0.384}, {"size": 1024, "defocus_nm": -2870.0, "score": 0.416, "second": 0.324}, {"size": 512, "defocus_nm": 3130.0, "score": 0.344, "second": 0.256}, {"size": 1024, "defocus_nm": -4080.0, "score": 0.421, "second": 0.42}, {"size": 512, "defocus_nm": -4520.0, "score": 0.358, "second": 0.353}, {"size": 1024, "defocus_nm": -400.0, "score": 0.367, "second": 0.313}, {"size": 512, "defocus_nm": -2070.0, "score": 0.292, "second": 0.226}, {"size": 1024, "defocus_nm": -300.0, "score": 0.427, "second": 0.384}, {"size": 512, "defocus_nm":
images in order (true values from the twin, which the skill cannot see):
  {"defocus_nm": 1038.04, "size": 512, "lens_nm": -304, "stage_xy_um": [4.03, -2.61], "mean": 58157.2, "contrast": 0.0099}
  {"defocus_nm": 3044.038, "size": 512, "lens_nm": 1696, "stage_xy_um": [4.03, -2.61], "mean": 60230.4, "contrast": 0.0097}
  {"defocus_nm": -961.947, "size": 512, "lens_nm": -2304, "stage_xy_um": [4.03, -2.61], "mean": 56209.3, "contrast": 0.0101}
  {"defocus_nm": 1044.041, "size": 1024, "lens_nm": -304, "stage_xy_um": [4.03, -2.61], "mean": 14543.3, "contrast": 0.0193}
  {"defocus_nm": 3044.036, "size": 1024, "lens_nm": 1696, "stage_xy_um": [4.03, -2.61], "mean": 15058.8, "contrast": 0.0189}
  {"defocus_nm": -961.951, "size": 1024, "lens_nm": -2304, "stage_xy_um": [4.03, -2.61], "mean": 14051.2, "contrast": 0.0196}
  {"defocus_nm": 1044.063, "size": 512, "lens_nm": -304, "stage_xy_um": [4.43, -2.61], "mean": 58162.7, "contrast": 0.0099}
  {"defocus_nm": 3044.055, "size": 512, "lens_nm": 1696, "stage_xy_um": [4.43, -2.61], "mean": 60226.3, "contrast": 0.0097}
  {"defocus_nm": -961.95, "size": 512, "lens_nm": -2304, "stage_xy_um": [4.43, -2.61], "mean": 56197.2, "contrast": 0.0101}
  {"defocus_nm": 1044.047, "size": 1024, "lens_nm": -304, "stage_xy_um": [4.43, -2.61], "mean": 14541.1, "contrast": 0.0193}
  {"defocus_nm": 3044.041, "size": 1024, "lens_nm": 1696, "stage_xy_um": [4.43, -2.61], "mean": 15056.9, "contrast": 0.0189}
  {"defocus_nm": -961.956, "size": 1024, "lens_nm": -2304, "stage_xy_um": [4.43, -2.61], "mean": 14049.7, "contrast": 0.0196}
  {"defocus_nm": 1044.047, "size": 512, "lens_nm": -304, "stage_xy_um": [4.04, -2.22], "mean": 58170.5, "contrast": 0.0099}
  {"defocus_nm": 3044.044, "size": 512, "lens_nm": 1696, "stage_xy_um": [4.04, -2.22], "mean": 60224.6, "contrast": 0.0097}
  {"defocus_nm": -961.956, "size": 512, "lens_nm": -2304, "stage_xy_um": [4.04, -2.22], "mean": 56202.3, "contrast": 0.0101}
  {"defocus_nm": 1044.055, "size": 1024, "lens_nm": -304, "stage_xy_um": [4.04, -2.22], "mean": 14541.7, "contrast": 0.0192}
  {"defocus_nm": 3044.053, "size": 1024, "lens_nm": 1696, "stage_xy_um": [4.04, -2.22], "mean": 15058.0, "contrast": 0.0189}
  {"defocus_nm": -961.941, "size": 1024, "lens_nm": -2304, "stage_xy_um": [4.04, -2.22], "mean": 14050.6, "contrast": 0.0196}
  {"defocus_nm": 1044.059, "size": 512, "lens_nm": -304, "stage_xy_um": [3.63, -2.6], "mean": 58163.3, "contrast": 0.0099}
  {"defocus_nm": 3044.055, "size": 512, "lens_nm": 1696, "stage_xy_um": [3.63, -2.6], "mean": 60223.4, "contrast": 0.0097}
  {"defocus_nm": -961.95, "size": 512, "lens_nm": -2304, "stage_xy_um": [3.63, -2.6], "mean": 56204.7, "contrast": 0.0101}
  {"defocus_nm": 1044.059, "size": 1024, "lens_nm": -304, "stage_xy_um": [3.63, -2.6], "mean": 14543.0, "contrast": 0.0192}
  {"defocus_nm": 3044.039, "size": 1024, "lens_nm": 1696, "stage_xy_um": [3.63, -2.6], "mean": 15057.0, "contrast": 0.0189}
  {"defocus_nm": -961.958, "size": 1024, "lens_nm": -2304, "stage_xy_um": [3.63, -2.6], "mean": 14049.5, "contrast": 0.0196}
  {"defocus_nm": 1044.035, "size": 512, "lens_nm": -304, "stage_xy_um": [4.02, -3.01], "mean": 58171.4, "contrast": 0.0099}
  {"defocus_nm": 3044.025, "size": 512, "lens_nm": 1696, "stage_xy_um": [4.02, -3.01], "mean": 60227.3, "contrast": 0.0098}
  {"defocus_nm": -961.97, "size": 512, "lens_nm": -2304, "stage_xy_um": [4.02, -3.01], "mean": 56199.2, "contrast": 0.0101}
  {"defocus_nm": 1044.024, "size": 1024, "lens_nm": -304, "stage_xy_um": [4.02, -3.01], "mean": 14541.1, "contrast": 0.0192}
  {"defocus_nm": 3044.037, "size": 1024, "lens_nm": 1696, "stage_xy_um": [4.02, -3.01], "mean": 15057.7, "contrast": 0.0189}
  {"defocus_nm": -961.965, "size": 1024, "lens_nm": -2304, "stage_xy_um": [4.02, -3.01], "mean": 14052.5, "contrast": 0.0196}

Find the cause of the failures in the evidence, then write the repaired complete file.

# Budget
Replies left, including this one: 7. Experiments you may still run: 0. Reply with the complete skill in a ```python block.